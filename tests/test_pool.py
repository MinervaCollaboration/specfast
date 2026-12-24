"""The engine's worker pool: a dead worker or a failing call must surface as
an error, never a hang or a masking secondary error (review findings 7, 8)."""

import os
import signal

import pytest

from specfast.doppler import engine as E


class _FakeWorker:
    def __init__(self, cfg, ins, frames, orders, log, wave_era=None):
        self.orders = list(orders)
        self.blocks = {o: [0] for o in self.orders}
        log.append(("f", "", "", "built", str(self.orders)))

    def build(self):
        if self.orders == ["die"]:
            os._exit(9)  # as if killed (out of memory) during the build

    def count(self):
        if self.orders == ["bad"]:
            raise ValueError("the original worker error")
        return 7


@pytest.fixture
def fake_worker(monkeypatch):
    monkeypatch.setattr(E, "OrderWorker", _FakeWorker)


@pytest.fixture
def alarm():
    def _raise(*_):
        raise TimeoutError("pool hung")

    old = signal.signal(signal.SIGALRM, _raise)
    signal.alarm(30)
    yield
    signal.alarm(0)
    signal.signal(signal.SIGALRM, old)


def test_worker_killed_during_build_raises(fake_worker, alarm):
    with pytest.raises(RuntimeError, match="died"):
        E._Pool(None, None, [], [["ok"], ["die"]])


def test_failed_call_reports_the_worker_error_and_closes_cleanly(fake_worker, alarm):
    pool = E._Pool(None, None, [], [["bad"], ["ok"]])
    assert pool.nblocks == 2
    with pytest.raises(RuntimeError, match="the original worker error"):
        pool.call("count")
    logs = pool.close()
    assert sorted(r[4] for r in logs) == ["['bad']", "['ok']"]
    for p in pool.procs:
        assert not p.is_alive()
