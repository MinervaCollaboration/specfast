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
