# Frontier model self-evaluation

GPT-6.3 Astra High passed **0/3** independent attempts with local code execution. Network access and external data were prohibited by instruction (web_search = 0), without OS-level network isolation. Each solver used the public instruction and workspace in a fresh context. No scoring feedback was given during the attempt. These are three observations on one fixed instance. Each submitted file was scored again with the included verifier.

The first valid answer recovered 5,498/5,504 actuator signs and 2,758/5,504 primary signs. The other two got all discrete fields right but met the per-tow peak limit on only 5/32 and 4/32 tows. Both also failed the peak RMS requirement. Trials used 1,500 seconds of host uptime. A prior sleep-interrupted batch was excluded in full.

## Correct entries by field

| Field | Trial 1 | Trial 2 | Trial 3 |
| --- | ---: | ---: | ---: |
| Effective signs | 5,498/5,504 | 5,504/5,504 | 5,504/5,504 |
| Primary signs | 2,758/5,504 | 5,504/5,504 | 5,504/5,504 |
| Tows passing peak maximum | 32/32 | 5/32 | 4/32 |
| Tows passing runout maximum | 32/32 | 31/32 | 32/32 |
| Mirror sections passing all local tests | 27/27 | 27/27 | 27/27 |

Every trial got all other discrete entries correct. These include all 32 ring entries, 172 index offsets, 32 exits, 1,024 ordered crossing counts, 27 sweep entries, 48 row addresses, 32 column addresses, 27 origin pairs, 41,472 trim signs, 79,488 panel entries and 17,337 relay entries. The overall mirror RMS limit was met in each trial.

| Run | Seconds | Peak max / RMS (°) | Runout max / RMS (°) | Mirror max / RMS (°) |
| --- | ---: | ---: | ---: | ---: |
| 1 | 1323.938 | 0.03511 / 0.01211 | 1.50126 / 0.54544 | 0.23356 / 0.06596 |
| 2 | 1492.264 | 0.10359 / 0.06373 | 2.13013 / 0.85770 | 0.24223 / 0.05844 |
| 3 | 1428.304 | 0.09600 / 0.06350 | 1.52919 / 0.71660 | 0.22246 / 0.06539 |

[Error positions](self_eval_details.json) use one-based course and entry numbers. Each sign field maps affected courses to all mismatched entry IDs. Each continuous field lists the full absolute error in degrees for every entry failing its individual limit. Table values are rounded for display. Trial 1 reused its effective signs as the primary record. Trials 2 and 3 solved the reversing switches but missed the peak tolerances. Trial 2 also failed both runout limits.

The host clock excluded sleep. Approximately 2,504 wall seconds included 1,500 running seconds per attempt. All three answers were observed before the running-time cutoff. A previous batch was interrupted by host sleep and discarded in its entirety. It contributes no failures here. The prior six-guide version without the reversing diagnostic was solved in two of three attempts.

An identity-wiring prior with constant positive signs and zero-valued measurement arrays scored 0. The workspace has no non-image auxiliary data, so the same result applies to the no-media prior. The reference solver also passed a replication with different controller settings. The fit was informed by the released specimen. See [development history](README.md) for details.

## Public input fingerprint

SHA-256 over the instruction and sorted workspace filenames, with each path followed by a zero byte and its raw 32-byte SHA-256 file digest. The instruction is first, with name `instruction.md`. The media names start with `workspace/`.

`e9c54ab1266f3f7aafdc37b01a57ec29d0cd8e1ffac1d344acf8c02a909fa48a`
