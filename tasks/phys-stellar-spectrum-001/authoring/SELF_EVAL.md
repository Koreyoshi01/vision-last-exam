# Frontier model self-evaluation

The submitted task allows 30 minutes (1,800 seconds). The results below are from a separate 20-minute pilot. A subsequent run with the longer budget was cancelled after approximately 135 seconds for resource reasons, before any file was submitted. It is excluded. No full 30-minute outcome is available.

GPT-6.3 Astra High passed **0/3** independent blind trials on version 0.3.0 with 1,200 seconds per attempt. Each solver started in a fresh Codex context with just the instructions and 38 PNGs as task data. It could write and run code, including Python and C++. No outside resources, web search (`web_search = 0`), other agents or grader feedback were permitted. The required macOS command wrapper denied network access and blocked access to the project and other trial directories. The block applied to commands in that wrapper. There was no host-wide firewall.

The three attempts ran sequentially in separate local workspaces outside Harbor and Docker. The clock started on the first invocation of the wrapper. Each 1,200-second budget includes reasoning and computation while the host was awake. A separate observer sampled answer.json every 50 ms, recorded a snapshot halfway through the attempt and kept the last complete file observed by the end. It did not send feedback. Finishing early was allowed. A write timestamp can precede further work on the inverse.

The same verifier scored both checkpoints. We replayed its decisions on the saved files. A missing answer earns zero. Exact matches count distinct eight-integer rows that also occur in the true star set. These counts diagnose progress and give no partial credit. A provisional file may contain a fallback guess.

| Trial | 600 s snapshot | Last write (s) | Final distinct valid rows | Final exact matches | Reward |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | no file | 1154.1 | 2500 | 0/2500 | 0 |
| 2 | no file | 1120.3 | 2500 | 0/2500 | 0 |
| 3 | no file | 1195.6 | 2500 | 0/2500 | 0 |

## What the solvers reported

1. Reported recovering the camera, fiber and thermal signals and parts of the spatial and monitor calibration. Channel rotations and the strip relays remained unresolved. Submitted a random catalog satisfying the centering conditions.
2. Reported reaching the calibrated spatial and channel transforms. The six delay stages and strip relays remained unresolved. Submitted a fallback catalog constructed from normalized channel readings.
3. Reported reaching the multiplexer but leaving the six delay stages and strip routing unresolved. Submitted a fit using assumed routing and grating settings.

After scoring, we compared each solver's saved deflector arrays with the simulator. All three matched all 4,690 settings exactly. These intermediate measurements earn no credit. Runs 2 and 3 reported the six differential delay stages as unresolved. All three delivered files before the deadline, but none completed the inversion. Their scores reflect partial solutions under a finite budget. A longer run could yield a different outcome.

## Earlier attempts

An earlier set of three fresh contexts scored **0/3** with 600 seconds on exactly the same prompt, images, ground truth and verifier. Each produced a fallback catalog with zero exact matches. Those attempts ran concurrently on one Mac under high load. The new 600-second snapshots are intermediate observations of three longer runs, not three additional independent attempts. Differences between rounds could reflect scheduling and host load as well as time budget.

Astra High passed 3/3 on version 0.1.0 and 3/3 on 0.2.0. Both used 1,500 seconds and simpler optical models. The comparisons across versions do not separate the effects of optical changes from the time budget.

The input SHA-256 is `fa8eb81cfb2e0a8d0bf13a2b48f7f30799eee3f2025635a633c9964d53128780`. Hash instruction.md first, then the PNGs in ascending filename order with a workspace/ prefix. For each file append its UTF-8 relative name, a zero byte and its binary SHA-256 digest to a running SHA-256. The [machine-readable records](self_eval_details.json) include both rounds on this input. The [reference and validation notes](README.md) cover recovery of 2,500/2,500 sources from public inputs and limits of the uniqueness argument. These results describe this instance and evaluation protocol.
