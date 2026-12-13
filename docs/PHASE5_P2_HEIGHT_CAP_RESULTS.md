# Phase 5 · WS-C: Egg-Drop (P2) Re-Ranking by Venue Drop-Height Cap

*2026-12-13. Every number below comes from the OpenCourant explicit-impact simulation with the uncalibrated Weibull eggshell model (simulation only, uncalibrated). None of it is a physical measurement.*

## 1. Why the ranking depends on the venue

The official score is P = H_survived / total assembly mass. If the venue cannot drop higher than H_cap, every cage that survives H_cap gets the same numerator. **The lightest cage that reaches the cap wins.** Ballast beyond what the cap needs is wasted. Drops start at 4 ft and rise 2 ft per round, so a 24 ft result needs 11 successful rounds.

Architecture constraint: P2 must share P1's architecture. The Phase 5 cube redesign (`P1-TD-012`, about 123–193 N/g) is **TOPO_DUAL**. Choosing `P2_AEGIS_V2_ALT` would therefore force P1 back to AEGIS and give up that gain. So the search for new light cages covered TOPO_DUAL only.

## 2. Method

| Step | Tool | Output |
|---|---|---|
| Capped scoring | `optimization/official_scoring.py` `height_cap_ft=` (default None = unchanged) | — |
| Light-cage search, 16 ft and 18 ft caps (30 trials each, TOPO_DUAL, PA12 MJF / PA11 SLS) | `run_official_score_optimization.py --height-cap N` (own study, log and work dir) | `optimization/official_score_trials_cap{16,18}ft.jsonl` |
| Exact-CAD verification of the 4 best plus an AEGIS control | `scripts/p2_verify_light_candidates.py` (same verifier as `VERIFIED_FINAL_LEADERBOARD.csv`) | `optimization/p2_light_verified.jsonl` |
| Re-rank, caps 12–24 ft | `scripts/p2_height_cap_rerank.py` | `optimization/p2_height_cap_rerank.{csv,json}` |

Scoring rules for the re-rank:
- **Score:** the average official score over 40/45/50/55/60 g eggs. The height used is the **repeated-drop** verified height, which is conservative for a multi-round campaign.
- **Round-by-round expected value:** each drop survives with probability p, applied every round up to the cap. The table shows p = 0.97, a stand-in for real-egg scatter until WS-D calibration exists.

**Reproducibility control:** `CTRL-AEGIS_V2_ALT` was re-run through the verifier. It reproduced the frozen repeated-drop heights exactly (18/18/16/16/14 ft). Its single-drop height at 40 g came out at 20 ft vs 18 ft, but only because the frozen run stopped its height grid at 18 ft.

**The screening stage overestimates height. Always verify.** Screening predicted 16 ft at 50 g for `P2-LT-01`; the exact-CAD verifier gave 12 ft. Phase 4 screening logs are also stale: re-running a logged trial on the current code changed 46.6 g / 16 ft to 48.7 g / 14 ft. Neither kind of screening record is used in the ranking.

## 3. Verified light cages (new)

| ID | Material / cushion | OD | Protector | H repeated-drop at 40/45/50/55/60 g (ft) | ±15 % / 0.25 mm imperfection audits | Verdict |
|---|---|---:|---:|---|---|---|
| **P2-LT-02** | PA11 SLS / tensegrity | 267.6 mm | **53.48 g** | 20/20/18/18/16 | all ≥ 98.6 % | **Pick for an 18–20 ft cap** |
| **P2-LT-03** | PA11 SLS (hollow 0.31) / tensegrity | 220.6 mm | **41.62 g** | 18/16/14/14/12 | all ≥ 97.5 % | **Pick for a ≤ 16 ft cap** |
| P2-LT-01 | PA12 MJF / tensegrity | 233.5 mm | 37.76 g | 18/16/12/10/8 | all ≥ 99.2 % | Dominated |
| P2-LT-04 | PA12 MJF / tensegrity | 233.5 mm | 36.94 g | 16/14/14/12/10 | **imperfection 23 %, soft −15 % 0 %** | **Rejected (fragile)** |

The frozen `P2_AEGIS_V2_ALT` also fails a robustness audit at its own verified height: its egg survival falls to **31.8 % with −15 % material/cushion** at 18 ft. Its 2nd-drop egg survival is also only 44 % at 50 g. The frozen leaderboard already recorded both values (`audit_soft15_mc_pct` = 31.75, `drop2_min_mc_pct` = 44.16 at 50 g).

## 4. Score by venue cap (average over 40–60 g eggs; deterministic / expected at p = 0.97)

| Cap | SERP_FINAL 65.6 g | TENS_FINAL 67.4 g | AEGIS_V2 47.3 g ✱ | **LT-02 53.5 g** | **LT-03 41.6 g** | Best TOPO_DUAL |
|---:|---:|---:|---:|---:|---:|---|
| 12 | 0.104 / 0.096 | 0.103 / 0.095 | 0.124 / 0.115 | 0.117 / 0.108 | **0.132 / 0.122** | LT-03 |
| 14 | 0.122 / 0.111 | 0.120 / 0.109 | 0.145 / 0.132 | 0.136 / 0.124 | **0.150 / 0.137** | LT-03 |
| 16 | 0.139 / 0.125 | 0.137 / 0.123 | 0.162 / 0.145 | 0.155 / 0.139 | **0.159 / 0.144** | LT-03 (ties AEGIS) |
| 18 | 0.156 / 0.138 | 0.154 / 0.136 | 0.171 / 0.152 | **0.171 / 0.152** | 0.164 / 0.148 | LT-02 (ties AEGIS) |
| 20 | 0.174 / 0.152 | 0.168 / 0.147 | 0.171 / 0.152 | **0.180 / 0.158** | 0.164 / 0.148 | LT-02 (best overall) |
| 22 | **0.188 / 0.162** | 0.179 / 0.155 | 0.171 / 0.152 | 0.180 / 0.158 | 0.164 / 0.148 | SERP_FINAL |
| 24 | **0.199 / 0.170** | 0.182 / 0.157 | 0.171 / 0.152 | 0.180 / 0.158 | 0.164 / 0.148 | SERP_FINAL |

✱ AEGIS_V2 would need P1 to switch to the AEGIS architecture (see §1), and it fails the −15 % audit.

## 5. Recommendation (input to gates G1/G2)

1. **Drop AEGIS_V2 as the backup pair.** The TOPO_DUAL family now matches or beats it at every cap, keeps the `P1-TD-012` pairing, and passes the robustness audits where AEGIS does not.
2. **The P2 pick follows the organizers' answer to the venue-height question (Q3):**
   - cap ≤ 16 ft → **P2-LT-03** (41.6 g)
   - cap 18–20 ft → **P2-LT-02** (53.5 g)
   - cap ≥ 22 ft or no cap → **P2_TOPO_DUAL_SERP_FINAL** (65.6 g, unchanged)
3. **If there's no answer by G2 (Dec 22), order LT-02 + SERP_FINAL.** Together they cover every cap within about 0.02 ft/g of the best. LT-02 is also smaller (268 mm vs 291 mm OD), which eases the build-volume fit.
4. **Materials:** LT-02 and LT-03 are **PA11 SLS**, while `P1-TD-012` is PA12 MJF. Organizer question Q8 (same architecture, different material) now matters. If the answer is "same material", re-verify LT-02/LT-03 in PA12 MJF before ordering.
5. **These cage scores are all limited by the egg model.** At p = 0.97 per drop, an 8–11 round campaign loses 15–25 % of its expected score. Calibrating p with real eggs (WS-D) matters more than another round of geometry tuning.

## 6. Reproduce

```powershell
.venv\Scripts\python.exe scripts\run_official_score_optimization.py --height-cap 16 --resume --n-trials 30 --n-jobs 1
.venv\Scripts\python.exe scripts\run_official_score_optimization.py --height-cap 18 --resume --n-trials 30 --n-jobs 1
.venv\Scripts\python.exe scripts\p2_verify_light_candidates.py --workers 2
.venv\Scripts\python.exe scripts\p2_height_cap_rerank.py
```
