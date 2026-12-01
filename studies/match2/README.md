# match2: header-pointing frame-to-TOI matching for toi1/toi2 (pre-registration)

Pre-registered 2026-11-30, before the toi1/toi2 tables were recomputed with the new frame set.
Analysis scripts (outside the repo): match1m (matching rule), prep1m (frame flags with the new
gate), rvP1m (PHOENIX block RVs rerun on on-target frames), link1m, drive1m, drive2m (the unchanged
toi1 assemble1/run1/val1/tables1 and toi2 vet2/val2, pointed at new result directories). The toi1
and toi2 results are kept; the corrected ones are written next to them as toi1m and toi2m.

## Why

toi1 assigned archival NRES frames to TOI hosts by the archive's OBJECT name or by position. The
position separation (`sep`) was measured from the archive search-area centre, which is often 1-5'
off the actual pointing, so "position_loose" matches (sep up to 300") were accepted for frames of
other stars. An audit of every loosely matched frame (3531 sample frames; 1555 position_loose,
1846 name_only) found that the BANZAI header RA/DEC (the requested J2000 position) is the reliable
pointing: on the 130 exact-match frames it agrees with the TOI-catalogue position to a median
0.2-0.4". The audit found 70 frames off target: 9 hosts where every frame is another star, one wide
co-moving companion frame (TOI-2459.01, HD 36223), and 4 hosts with some off-target frames.

## The rule (toi1 matching step, primary on-target test)

- hdr_sep = min(separation of the header RA/DEC from the TOI-catalogue J2000 position, separation
  from that position moved to the observation epoch with the catalogue proper motion) [arcsec].
- hdr_tol = 5" + 30 yr x |PM|.
- A frame is on target (hdr_on) if hdr_sep <= hdr_tol. Only on-target frames are used. A frame
  without a header pointing would not be used (none in the sample).
- `sep` (archive area centre) is kept in the frame table for reference only.
- OBJECT name cross-check (recorded, not a gate): the OBJECT string resolved by SIMBAD; name_ok if
  its position is within hdr_tol of the host or the TIC is among its identifiers; name_agrees
  records whether name and pointing agree.
- Per-frame columns: hdr_sep, hdr_sep_j2000, hdr_sep_epoch, hdr_tol, hdr_on, hdr_verdict
  (on/off/no_header), name_sep, name_ok, name_agrees. Frame flag `off_target` = not hdr_on.
- The toi1 absolute-RV wrong-target test stays as a second, independent frame flag, now evaluated
  on on-target frames only (off-target frames no longer enter a host's median velocity).
- Host flag: off_target_host if more than half of the host's frames are off target;
  wrong_target_host = the toi1 rule OR off_target_host.
- PHOENIX block RVs: unchanged toi1 values, except for hosts where an off-target frame was among
  the 3 highest-S/N frames used to choose the template broadening; those hosts are rerun with
  on-target frames only: TIC 192790476 (TOI-2459), 247906954 (TOI-5125), 360156606 (TOI-1227).
- Everything else (wavelengths, zero-points, cells, fit models, rules) is unchanged.

Frame-level result of the rule (already known from the audit, reproduced exactly by match1m):
3461 on, 70 off (43 position_loose, 27 name_only; set C 26 on 8 hosts, set P 44 on 6 hosts).

## What is rerun

toi1: prep (frame flags), assemble (exposure RVs), run1 (K fits), val1 (set-C validation, set-P
products), tables1 (toi_summary.csv, rv_exposures.csv). toi2: vet2 (sets P and C), val2
(vet_table.csv, summary.txt). The toi1 sensitivity variants (blue weight 0/1, no-zero-point
frames excluded, position-loose excluded) are not rerun.

## Expected effect (pre-registered)

- **Retractions** (a fit was reported on the wrong star; each becomes no_data with
  wrong_target_host True): TOI-877.01 (toi1 ok, 5778 +- 1272 m/s; toi2 5725 +- 23, K/sigma 250;
  the star observed is HD 47540), TOI-6066.01 (toi1 and toi2 ok; the TOI-6065 host),
  TOI-3052.01 (toi1 and toi2 ok; HD 106906), TOI-3063.01 (toi2 ok, -16309 +- 2675, -6.1 sigma;
  QY Car, a Be star; toi1 insufficient).
- **To no_data** (currently one_visit or insufficient from wrong-star frames): TOI-7909.01,
  5982.01, 1943.01, with wrong_target_host True.
- **TOI-2459.01:** the companion frame is dropped; it stays one_visit (toi2) / insufficient (toi1).
- Already no_data with wrong_target_host True: TOI-5993.01, 2176.01 (no change).
- Partial hosts TOI-5125, 144, 677, 1227: no change in status or K (their off-target frames were
  already unused). TOI-5125 and 1227 get new block RVs (new broadening choice) but have no K
  (insufficient / no data) before or after.
- **Set-C validation statistic unchanged:** toi1 46 planets on 36 hosts, 0.985 [0.963, 1.199],
  pull rms 1.00, PASS; toi2 models A and Z unchanged. No wrong or ambiguous host carries a
  validation planet.
- Set P counts: toi1 ok 52 -> 49, insufficient 65 -> 63, no_data 6 -> 11; detections K/sigma_K >= 3
  8 -> 7 (TOI-877.01 removed). toi2 ok 93 -> 89, one_visit 24 -> 23, no_data 6 -> 11; K/sigma_K >= 3
  16 -> 15, <= -3 7 -> 6, K/sigma_K >= 6 8 -> 7.
- Set C counts: toi1 insufficient 54 -> 52, no_data 145 -> 147; toi2 one_visit 32 -> 30, no_data
  145 -> 147.
- No other row of toi_summary.csv or vet_table.csv changes. Any other change will be explained.

## Results (2026-11-30)

Every pre-registered expectation held, and no other TOI row changed.

### Frames
- 3461 frames on target, 70 off target (43 position_loose, 27 name_only), on 14 hosts. The rule
  reproduces the audit frame by frame.
- Header separation of the on-target frames (median / 95th percentile): position 0.04" / 0.72",
  name+position 0.24" / 1.57", name_only 0.42" / 2.04", position_loose 0.74" / 1.60".
- OBJECT name cross-check: 3132 frames have a resolved name. For 27 frames the name points at the
  TOI host but the pointing does not: all 9 TOI-6066 frames (OBJECT is the TOI-6066 TIC, but the
  pointing is the TOI-6065 host) and the off-target frames of the partial hosts TOI-5125, 144, 677
  and 1227. In every case the pointing decides.
- Usable frames: set C 1765 -> 1759, set P 1080 -> 1042. Frames flagged by the absolute-RV
  wrong-target test: C 35 -> 31, P 69 -> 64. All 9 frames that changed flag are off-target frames,
  which now carry the off_target flag instead.
- wrong_target_host: C 4 -> 6, P 7 -> 12. The 7 new ones are the 7 all-off-target hosts
  (TOI-877, 6066, 3052, 3063, 7909, 5982, 1943).

### toi1 (toi_summary.csv; 9 TOIs changed)
- Retracted: TOI-877.01 (ok, 5778 +- 1272 m/s), TOI-6066.01 (ok, 26 +- 62), TOI-3052.01 (ok,
  -258 +- 711). All three are now no_data with wrong_target_host True.
- To no_data, from insufficient: TOI-3063.01, 7909.01, 5982.01, 1943.01.
- TOI-2459.01: n_exp 2 -> 1, still insufficient.
- TOI-5125.01: still insufficient (one visit). Only med_err changed, 166 -> 530 m/s (explained below).
- Status counts: C 77 ok / 52 insufficient / 147 no data / 6 no period; P 49 / 63 / 11 / 3.
- Set C validation: 46 planets on 36 hosts, 0.985 [0.963, 1.199], pull rms 1.00 [0.77, 1.21],
  PASS. Identical to toi1.
- Set P: 49 fitted; 7 with K/sigma_K >= 3 (4 >= 5); 1 with K/sigma_K <= -3; useful upper limits
  3 of 47.

### toi2 (vet_table.csv; 7 TOIs changed)
- Retracted: TOI-877.01 (5725 +- 23, K/sigma 250), TOI-6066.01 (29 +- 16), TOI-3052.01
  (99 +- 107) and TOI-3063.01 (-16309 +- 2675, -6.1 sigma). All four are now no_data.
- To no_data, from one_visit: TOI-7909.01, 5982.01, 1943.01.
- TOI-2459.01 stays one_visit. Its row is unchanged, because vet_table has no exposure count for
  one-visit TOIs.
- Set P: 89 fitted (88 excluding the one wrong-target host), 23 one_visit, 11 no_data. Signs:
  K/sigma_K >= 3: 15; <= -3: 6; >= 6: 7; K_up95 < K_pred: 3 of 85. The confounded list is the same
  6 TOIs.
- Set C: models A and Z are unchanged (0.899 [0.674, 0.987], pull rms 1.99; Z 1.84). Both FAIL, as
  before.

### Changes not named in the pre-registration (explained)
- **TOI-5125 (TIC 247906954).** Its off-target frame (the TOI-5140 host, S/N 191) had set the
  template broadening. After the rerun on the 3 on-target frames, the best broadening is 40 km/s,
  not 5 km/s.
  - Absolute RVs are now self-consistent: 19.6-21.4 km/s, against 33.7, 33.4 and 22.2 km/s before.
  - Exposure RVs and their errors changed (median error 166 -> 530 m/s), as expected for a
    broad-lined 6700 K star.
  - No K before or after (one visit).
- **TOI-2459 (TIC 192790476).** Its single remaining frame's RV changed (335 -> 493 m/s), because
  block velocities are centred on the star's mean over its frames. No K before or after.
- **TOI-1227 (TIC 360156606).** Rerun with its one on-target frame. That frame has S/N < 10, so it
  is unused before and after, and nothing downstream changed.
- **rv_exposures.csv.** The rows of all 70 off-target frames now carry an `off_target` flag and no
  RV.

### Not investigated (noted for follow-up)
- **TOI-5394 (TIC 61109252).** toi1 flagged all 6 frames as wrong target from the absolute RV, but
  the pointing and the name are both on the host. The star is probably a spectroscopic binary, or
  SIMBAD's RV is wrong. The frames stay flagged (rule unchanged).
- **TOI-2048.** On 2 frames, the absolute RV is 55 km/s from SIMBAD's, though the pointing is on
  target.
- **TOI-1643.** A neighbour 2 mag fainter (TESS) lies 3.1" away, so the fibre may be
  contaminated.

### Files
- `toi_summary.csv` and `vet_table.csv` (this directory): corrected versions of the toi1 and toi2
  tables, with the same columns.
- `changed_rows.csv`: every changed cell of those two tables (table, TOI, TIC, column, old, new).
- Ledger rows have the prefix `match2_` (11, in the results directories). They are not added to
  ledger.csv and give 0 validation errors.
