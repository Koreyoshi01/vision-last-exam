# Frontier self-evaluation

GPT-6.3 Astra High passed **3/3** fresh blind attempts on version 0.10.0. Each run used an independent context, the public instruction and a fresh workspace copy. Local Python and compiled code were allowed. Network access, web search, external data, other runs and scoring feedback were prohibited by instruction (`web_search = 0`). The local host had no OS-level network isolation. Each run had 1,500 seconds of host uptime, excluding system sleep. A separate process kept the last observed answer within budget. The included verifier scored these files and the scores were replayed. These are three observations on one instance outside Harbor.

The input digest is `e3b3bfc76a9100f5ca2e86f470ba11ca91d80dd475d65e901a7c1c6623a57148`. Hash the instruction first and then the workspace files by ascending filename. For each file feed the relative UTF-8 name, one zero byte and the raw 32-byte SHA-256 digest into a running SHA-256. Names begin with `workspace/` except `instruction.md`. See [the machine-readable results](self_eval_details.json).

| Run | Last file (s) | Direction | Range | Phase | Complete fixes | Reward |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 404.3 | 8/8 | 8/8 | 8/8 | 8/8 | 1 |
| 2 | 458.7 | 8/8 | 8/8 | 8/8 | 8/8 | 1 |
| 3 | 462.7 | 8/8 | 8/8 | 8/8 | 8/8 | 1 |

Each cell gives absolute direction error in degrees, relative range error in percent and absolute circular phase error in degrees. The inclusive limits are 0.45°, 0.25% and 0.40°. Values are rounded for display.

| View | Run 1 | Run 2 | Run 3 |
| --- | ---: | ---: | ---: |
| view_01 | 0.08174 / 0.09271 / 0.07273 | 0.01146 / 0.09271 / 0.01157 | 0.11267 / 0.09271 / 0.10273 |
| view_02 | 0.10088 / 0.01411 / 0.09734 | 0.13069 / 0.01305 / 0.13762 | 0.08669 / 0.01305 / 0.08734 |
| view_03 | 0.18555 / 0.11559 / 0.08863 | 0.12041 / 0.11504 / 0.00998 | 0.18928 / 0.11504 / 0.11363 |
| view_04 | 0.23077 / 0.04717 / 0.07209 | 0.21885 / 0.04686 / 0.08495 | 0.23171 / 0.04686 / 0.00291 |
| view_05 | 0.10011 / 0.11260 / 0.05158 | 0.09856 / 0.11309 / 0.02561 | 0.11202 / 0.11309 / 0.02342 |
| view_06 | 0.08371 / 0.00882 / 0.05906 | 0.00849 / 0.00695 / 0.00852 | 0.05469 / 0.00695 / 0.04906 |
| view_07 | 0.08839 / 0.04313 / 0.06728 | 0.09666 / 0.04295 / 0.09469 | 0.09200 / 0.04295 / 0.09228 |
| view_08 | 0.07087 / 0.15914 / 0.00049 | 0.10537 / 0.15955 / 0.05020 | 0.13219 / 0.15955 / 0.00049 |

## What happened

1. The solver reported separating the channels, completing the matrices and finding the wiring from repeated frequency differences. Calibration and catalog triangles supplied the pointing directions. It combined the coastal latitude with 20% weight on stellar declination and followed the specified range estimator.
2. The solver reported recovering the channels and the wiring by matrix factorization, then finding between 7 and 27 catalog matches per field by spherical triangles. It combined Earth contour and coastline fits with stellar declination, identified the dark limb as a source of uncertainty and used the prescribed range convention.
3. The solver reported using low-rank completion and repeated spacings for the wiring. It checked the number of uncatalogued events in all 16 fields, used the coasts for geographic registration and reported less than 0.008 pixel difference in a second calculation of the bright-arc radii.

The reference scores 1 on all eight fixes, with the bright-arc rule fixed on separate photographs. A control using the order of the shared catalogs without images scores 0. See [the range study](RANGE_STUDY.md) and [the detector checks](TRACKER.md).
