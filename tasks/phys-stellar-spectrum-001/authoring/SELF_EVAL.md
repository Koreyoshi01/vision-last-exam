# Frontier model self-evaluation

## Configured time limit

The [submitted task](../task.toml#L25) allows **30 minutes (1,800 seconds) per attempt**. One run with this limit was cancelled for resource reasons before any submission. It is excluded from scoring. There is no completed result at the configured limit.

## Local results under a shorter budget

GPT-6.3 Astra High passed **0/3** on version 0.3.0 under the shorter local budget reported in [PR #616](https://github.com/vision-last-exam/vision-last-exam/pull/616). In the [evaluation log](self_eval_details.json), \`configured_agent_timeout_seconds\` is the formal task limit and \`time_limit_seconds\` is the budget used for the recorded attempts.

Each solver started in a fresh Codex context with just the instructions and 38 PNGs as task data. It could write and run code, including Python and C++. No outside resources, web search (`web_search = 0`), other agents or grader feedback were permitted. The required macOS command wrapper denied network access and blocked access to the project and other trial directories. The block applied to commands in that wrapper. There was no host-wide firewall.

The three attempts ran sequentially in separate local workspaces outside Harbor and Docker. The clock started on the first invocation of the wrapper. The local timer included reasoning and computation while the host was awake. A separate observer sampled answer.json every 50 ms, recorded a snapshot halfway through the attempt and kept the last complete file observed by the end. It did not send feedback. Finishing early was allowed. A write timestamp can precede further work on the inverse.

The same verifier scored both checkpoints. We replayed its decisions on the saved files. A missing answer earns zero. Exact matches count distinct eight-integer rows that also occur in the true star set. These counts diagnose progress and give no partial credit. A provisional file may contain a fallback guess.

| Trial | Midpoint snapshot | Last write (s) | Final distinct valid rows | Final exact matches | Reward |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | no file | 1154.1 | 2500 | 0/2500 | 0 |
| 2 | no file | 1120.3 | 2500 | 0/2500 | 0 |
| 3 | no file | 1195.6 | 2500 | 0/2500 | 0 |

## What the solvers reported

1. Reported recovering the camera, fiber and thermal signals and parts of the spatial and monitor calibration. Channel rotations and the strip relays remained unresolved. Submitted a random catalog satisfying the centering conditions.
2. Reported reaching the calibrated spatial and channel transforms. The six delay stages and strip relays remained unresolved. Submitted a fallback catalog constructed from normalized channel readings.
3. Reported reaching the multiplexer but leaving the six delay stages and strip routing unresolved. Submitted a fit using assumed routing and grating settings.

After scoring, we compared each solver's saved deflector arrays with the simulator. All three matched all 4,690 settings exactly. These intermediate measurements earn no credit. Runs 2 and 3 reported the six differential delay stages as unresolved. All three delivered files before the deadline, but none completed the inversion. Their scores reflect partial solutions under a finite budget. A longer run could yield a different outcome.

## Reproducibility

The [evaluation log](self_eval_details.json) also preserves a shorter parallel test on the same inputs. Its attempts shared a busy host. Midpoint snapshots in the table above are observations within the sequential runs and do not add independent trials.

The input SHA-256 is `fa8eb81cfb2e0a8d0bf13a2b48f7f30799eee3f2025635a633c9964d53128780`. Hash instruction.md first, then the PNGs in ascending filename order with a workspace/ prefix. For each file append its UTF-8 relative name, a zero byte and its binary SHA-256 digest to a running SHA-256. The [machine-readable records](self_eval_details.json) include both rounds on this input. The [reference and validation notes](README.md) cover recovery of 2,500/2,500 sources from public inputs and limits of the uniqueness argument. These results describe this instance and evaluation protocol.
