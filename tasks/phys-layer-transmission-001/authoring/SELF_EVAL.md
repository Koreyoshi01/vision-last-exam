# Frontier model self-evaluation

GPT-6.3 Astra High passed **0/3** independent attempts with local code execution. Network access and external data were prohibited by instruction (web_search = 0), without OS-level network isolation. Each solver used the public instruction and workspace in a fresh context. No scoring feedback was given during the attempt. These are three observations on one fixed instance. Each submitted file was scored again with the included verifier.

The three valid, on-time answers had 4,124/8,192, 4,032/8,192 and 4,176/8,192 correct coating cells. Each trial was limited to 1,500 seconds. Reprojected under the recorded calibration, the answers reproduce only 2,648, 2,726 and 2,741 of 8,396 camera commands.

## Correct coating cells per sheet

| Sheet in submission order | Trial 1 | Trial 2 | Trial 3 |
| --- | ---: | ---: | ---: |
| 1 | 524/1,024 | 500/1,024 | 509/1,024 |
| 2 | 522/1,024 | 509/1,024 | 501/1,024 |
| 3 | 517/1,024 | 475/1,024 | 536/1,024 |
| 4 | 528/1,024 | 503/1,024 | 532/1,024 |
| 5 | 492/1,024 | 527/1,024 | 520/1,024 |
| 6 | 509/1,024 | 515/1,024 | 527/1,024 |
| 7 | 515/1,024 | 521/1,024 | 525/1,024 |
| 8 | 517/1,024 | 482/1,024 | 526/1,024 |
| Total | 4,124/8,192 | 4,032/8,192 | 4,176/8,192 |

[Error masks](self_eval_details.json) give every wrong coordinate, grouped by run and sheet number 1–8 in submission order. Each row and column follows the submitted 32 × 32 array. A 1 marks a mismatch and a 0 a match. The three submissions were recorded at 1,452.065, 1,473.306 and 1,474.321 seconds respectively. Scores depend on all cells matching exactly.

All three solvers reported uncertainty in the tension-dependent calibration. Their internal estimates are not scored. Forward prediction under the recorded calibration is a separate diagnostic. A prompt-only all-zero stack scores 0. There are no auxiliary non-image files, so the same prior applies to the no-media test. The earlier shear-only version was solved in three of three completed attempts.

The calibration strategy and part of the optical design are shared with an unpublished braid diagnostic. This instance uses its own calibration exposures, specimen and shear equations. Its output is a stack of coating maps. Optical uniqueness assumes correct control recovery.

## Public input fingerprint

SHA-256 over the instruction and sorted workspace filenames, with each path followed by a zero byte and its raw 32-byte SHA-256 file digest. The instruction is first, with name `instruction.md`. The media names start with `workspace/`.

`5d4c796b83012d678d5a05f4ec313c0b20a9257dffb532bca2766ffb7ce01ff5`
