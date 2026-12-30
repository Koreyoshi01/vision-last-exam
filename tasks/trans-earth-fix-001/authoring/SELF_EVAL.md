# Frontier self-evaluation

GPT-6.3 Astra High passed **0/3** fresh blind attempts on version 0.15.0. Each run used an independent context, the public instruction and a fresh workspace copy. Local Python and compiled code were allowed. Network access, web search, external data, other runs and scoring feedback were prohibited by instruction (`web_search = 0`). The agents were instructed to run their commands via a supplied macOS sandbox-exec wrapper with a network denial rule. This restriction applied to the wrapper, without a host-wide firewall. Each run had 1,500 seconds of host uptime, excluding system sleep. A separate process kept the last observed answer within budget. The included verifier scored these files and the scores were replayed. These are three observations on one instance outside Harbor. Prior development versions were tested separately and revised after successful runs. See the [development history](README.md).

The input digest is `9070a452ffc78fbbdf7a9d6020d4cae6e2ddcad53a0d13999e03f4011f5adb56`. Hash the instruction first and then the workspace files by ascending filename. For each file feed the relative UTF-8 name, one zero byte and the raw 32-byte SHA-256 digest into a running SHA-256. Names begin with `workspace/` except `instruction.md`. See [the machine-readable results](self_eval_details.json).

| Run | Last file (s) | Direction | Range | Twist | Complete fixes | Reward |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 198.3 | 8/8 | 8/8 | 0/8 | 0/8 | 0 |
| 2 | 1448.3 | 8/8 | 8/8 | 0/8 | 0/8 | 0 |
| 3 | 332.3 | 8/8 | 8/8 | 0/8 | 0/8 | 0 |

Last file is the time at which the scored answer was written. All three agents continued working on registration. The three scoring times, measured from the start of each run, were 1489.1, 1480.4, 1488.6 seconds.

Each cell gives absolute direction error in degrees, relative range error in percent and absolute circular relative twist error in degrees. The inclusive limits are 0.45°, 0.25% and 0.40°. Values are rounded for display.

| View | Run 1 | Run 2 | Run 3 |
| --- | ---: | ---: | ---: |
| view_01 | 0.03773 / 0.09271 / 135.53481 | 0.26711 / 0.09271 / 135.53481 | 0.11964 / 0.09271 / 135.53481 |
| view_02 | 0.17399 / 0.01411 / 169.74575 | 0.32835 / 0.01305 / 169.74575 | 0.14871 / 0.01411 / 169.74575 |
| view_03 | 0.12781 / 0.11559 / 73.55086 | 0.23536 / 0.11504 / 73.55086 | 0.18213 / 0.11559 / 73.55086 |
| view_04 | 0.16494 / 0.04717 / 154.49891 | 0.30162 / 0.04686 / 154.49891 | 0.25625 / 0.04717 / 154.49891 |
| view_05 | 0.12555 / 0.11260 / 38.72353 | 0.28738 / 0.11309 / 38.72353 | 0.06586 / 0.11260 / 38.72353 |
| view_06 | 0.04632 / 0.00882 / 51.67791 | 0.17617 / 0.00695 / 51.67791 | 0.13263 / 0.00882 / 51.67791 |
| view_07 | 0.08082 / 0.04313 / 68.77426 | 0.10227 / 0.04295 / 68.77426 | 0.12898 / 0.04313 / 68.77426 |
| view_08 | 0.03019 / 0.15914 / 179.07863 | 0.33442 / 0.15955 / 179.07863 | 0.06928 / 0.15914 / 179.07863 |

## What happened

1. Restored the Earth image guide and estimated direction and range from the coasts and bright arcs. Recovered the star catalog and reported relative event positions and optical calibration. Did not finish associating the detections with catalog stars. The submitted angles were zero placeholders.
2. Estimated all eight Earth positions and ranges. Recovered 5,000 catalog directions and reported both optical relays and event positions before the circular scanner. Did not finish undoing the grating, deflections and focal-plane distortion for stellar registration. Submitted zero placeholders for the angles.
3. Recovered the Earth images and estimated positions and bright-arc ranges. Reported the star catalog, relays, shapers and eight scan settings. Could not identify the diffraction copies, remove the scan distortions and register the stars in time. The last submitted file retained all eight zero placeholders.

The reference scores 1 on all eight fixes, with the bright-arc scale calibrated on separate photographs. A control using the order of the shared catalogs without images scores 0. See [the range study](RANGE_STUDY.md) and [the detector checks](TRACKER.md).
