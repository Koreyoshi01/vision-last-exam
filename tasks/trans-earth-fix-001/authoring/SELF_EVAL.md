# Frontier model self-evaluation

GPT-6.3 Astra High passed **0/3** independent attempts with local code execution. Network access and external data were prohibited by instruction (web_search = 0), without OS-level network isolation. Each solver used the public instruction and workspace in a fresh context. No scoring feedback was given during the attempt. These are three observations on one fixed instance. Each submitted file was scored again with the included verifier.

Each run passed direction and rotation on 8/8 views but range on 0/8. The maximum range errors were 0.5914%, 0.4432% and 0.4984%. The historical runs did not log duration. The configuration specifies 7,200 seconds.

## Per-view results

Every trial got 8/8 directions, 0/8 ranges and 8/8 rotations within tolerance, for 16/24 component checks and 0/8 complete views. Each cell gives absolute direction error in degrees, relative range error in percent and absolute circular rotation error in degrees, in that order. Limits are 0.45°, 0.25% and 0.40°. The table is rounded for display.

| View | Trial 1 | Trial 2 | Trial 3 |
| --- | ---: | ---: | ---: |
| view_01 | 0.10136 / 0.59138 / 0.08692 | 0.09878 / 0.44317 / 0.10228 | 0.10648 / 0.49545 / 0.10632 |
| view_02 | 0.09311 / 0.56499 / 0.08281 | 0.12934 / 0.42217 / 0.12821 | 0.13293 / 0.48204 / 0.13586 |
| view_03 | 0.24893 / 0.56727 / 0.10337 | 0.20398 / 0.44154 / 0.13289 | 0.17302 / 0.49165 / 0.10496 |
| view_04 | 0.32505 / 0.55783 / 0.04596 | 0.23846 / 0.43686 / 0.03952 | 0.21136 / 0.49845 / 0.08450 |
| view_05 | 0.08174 / 0.57347 / 0.05220 | 0.11493 / 0.41751 / 0.07199 | 0.13481 / 0.49445 / 0.09799 |
| view_06 | 0.13034 / 0.58341 / 0.05325 | 0.09761 / 0.41784 / 0.06673 | 0.09030 / 0.48893 / 0.06662 |
| view_07 | 0.13649 / 0.53808 / 0.07329 | 0.08962 / 0.40958 / 0.07658 | 0.07112 / 0.48806 / 0.05919 |
| view_08 | 0.07652 / 0.57211 / 0.00241 | 0.08981 / 0.41880 / 0.01575 | 0.09776 / 0.48649 / 0.02024 |

[Unrounded errors](self_eval_details.json) use the same order. The range limit corresponds to roughly one pixel of Earth radius. The submitted ranges failed systematically across the set. The tolerance study in [the author notes](README.md) includes all observations and previous, more permissive versions. The threshold was selected in development with earlier errors available.

The prompt-only prior predicted a zero center and phase with 1,500,000 km range. A separate no-image prior assigned successive coast coordinates, estimated phase from successive sky catalog entries and varied distance by the successive pilot offsets. Both returned 0. The global auxiliary data lack a visible registration to each specific exposure.

## Public input fingerprint

SHA-256 over the instruction and sorted workspace filenames, with each path followed by a zero byte and its raw 32-byte SHA-256 file digest. The instruction is first, with name `instruction.md`. The media names start with `workspace/`.

`9acbb302c629eeedfa39a90dc7c3b8db8ed4e1d60144962d8268bb165986d8d7`
