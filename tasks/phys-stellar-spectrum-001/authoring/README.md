# Reconstructing a moving star projector

D01 Physical Sciences · III. Super-Decoding · version 0.3.0

## Solvability Reason

Nineteen camera mosaics record pilot fields, heater references and multiplexed spectral measurements, while four images calibrate the spatial and channel modes. Panel vibrations, a glass test and twelve superposed spot fields determine the image slicers, and a translated four-port scan identifies the two programmable deflector tables. The resulting integer maps and tables admit one registration of the curved projections and shutter times, then one catalog of 2,500 emitters. The reference uses only the public measurements and verifies every projected count.

## Scientific scope

This is a **controlled simulation** of a laboratory star projector and a recording bench. The physical question is how to separate changing wavelength from image motion when overlapping slitless spectra have lost their exposure labels. The test uses a programmable field so that the source record and the exact contribution of every source to every detector bin are known before measurement. It makes no claim of on-sky observations. The discrete line coordinates, motion coefficients and clock ticks are settings of this projector. They are not distances, orbital elements or velocities in astronomical units.

Each monochromatic source illuminates one dispersed cell at each setting. Angles and wavelength shifts get mixed together on the same two-dimensional detector. The zoom and two crossed deflectors operate on discrete phase addresses in a programmable relay. Modular pitch division is the inverse of multiplying a grating index by an integer number of phase steps. A nonzero pitch on this prime-length lattice visits each address exactly once. The model uses ideal routing between bins. The crossed deflectors use the measured phase step at each address to route photons to the corresponding bin. A strip relay calibrates against the slopes of a compliant panel. An analog memory combines signed deviations from the mean and writes positive images to a thermal plate. A coherent probe of that plate produces the observed speckle fields. The probe is the coherent part of the experiment. Intensities from separate stars add before that stage. Unknown gains, thermal memory, sampling, overlapping calibration spots and integer detector rounding are included. Photon noise, motion during a single exposure, atmospheric turbulence and drift of the electronics are excluded.

The task has a different target from [the earlier navigation problem](https://github.com/vision-last-exam/vision-last-exam/pull/566). That task uses a catalog to identify directions and estimate camera and Earth geometry. Here the entire moving emission-line field is missing. There is no spacecraft, Earth observation, astrometric reference catalog or camera attitude to submit. The simulated scene, optical data, calibration measurements and inversion algorithms are specific to this task.

## Independent source record

[project.py](project.py) samples 2,500 integer eight-tuples independently, then subtracts their coordinate-wise modular mean to fix eight common offsets. It asserts distinctness and the centering constraints. [build.py](build.py) saves the sorted source list to the verifier before forming the first image. The source list is recorded directly, with no fit to the pictures. The optical settings use separate random streams. The generation conditions on the instrument, such as a nondegenerate pair of ruling directions and a well-conditioned splitter, are independent of the reconstruction and frontier errors. No evaluation star or frame is replaced during solving.

This fixes a discrete target. A one-bin change is a different source setting. The verifier compares complete sets, with no continuous tolerances or rounding of submitted numbers. One answer describes one field. Its 35 images have 87,500 detections, of which 37,130 land in bins with at least one other detection. All 35 projections enter the same optical memory. No source is provided as a separate crop or classification item. Changing two spectral slopes in opposite directions can preserve all five images at time zero while changing every one of the 30 images at other times.

## Reconstruction and evidence

The [reference pipeline](../solution/solve.py) receives just the 38 PNGs. It has no access to the source list, the installation record or the authoring code in the blind workspace.

1. [Read the speckles](READOUT.md). Use temporal subspaces, shared shifts and pilot wavefronts to invert the detector. Resolve the unknown fiber routing, match the two readouts at each time and use their quarter-order phase relation to recover the temperature. Heater patterns constrain both local conductances and distant pairs sharing thermal reservoirs.
2. [Separate the exposures](MIX.md). Fit feedback from rank constraints. Calibrate the two spatial mode bases and use the sparse monitor sweeps to reconstruct the channel response and recover the integer images from a joint space of delayed modes. The public maximum pre-round error is below 0.0014 count. The conditional identifiability argument assumes the exact window space and generic continuous projector settings.
3. [Calibrate the image slicers](PLATE.md). Estimate the sensor response and periodic lens distortion, identify the slopes in superposed spot fields and use the ring-down measurement to infer the panel response. Recover 3,082 relay detents and reverse their effect on the counts.
4. [Recover the deflector tables](DEFLECTORS.md). Estimate local wrapped phases, identify all 1,172 translation classes and resolve the unknown detector packing from repeated steps. Verify the resulting surface against all 127 translated measurements and the reference pattern.
5. [Reconstruct the catalog](CATALOG.md). Match common profiles under crossed deflections, identify the dispersers and solve for the clock, pitch and chromatic shifts. Out of 135 viable spectral calibrations only one satisfies the spatial moments. Of 3,378 possible trajectories, the counts force 2,500 and exclude 878. The reference reprojects the result into all 157,115 cells.

For this instance the discrete inverse from the calibrated count maps and steering tables is exhaustive. The analog calibration that precedes this step uses numerical fitting, conditioning checks and independent reconstruction experiments. The checks do not prove global uniqueness over all real-valued hardware parameters compatible with 16-bit pixels. Several intermediate coordinate choices, such as an overall optical phase, are immaterial to the source catalog.

## Validation

[The end-to-end experiments](check_optics.py) run the same image inverse on three installations. The second replaces the source catalog and ruling setup. The third keeps the source program but changes the rulings, mirror assembly, multiplexer and optical camera. Source and hardware records are used for comparison after reconstruction. Only the first scene supplies evaluation data.

| Experiment | Maximum display error | Exact count maps | Exact star records |
| --- | ---: | ---: | ---: |
| Public images | 0.00002117 | 35/35 | 2,500/2,500 |
| Replacement sky | 0.00002502 | 35/35 | 2,500/2,500 |
| Replacement optics | 0.00002072 | 35/35 | 2,500/2,500 |

Display errors are rounded upward in normalized brightness units. [Additional tests of the analog memory](check_mix.py) perturb each display pixel by up to 0.0002 and recover 35/35 integer images for two independent settings. [The wavefront check](check_readout.py) uses two brightness ranges and two optical instruments. The wider range exposed a weakness in direct correlation. The reference includes a second alignment using the heaters for this case. [The mirror check](check_rack.py) also tests three independent racks. [The scan check](check_deflectors.py) recovers every deflector step on five independent panels.

[Controls](controls.py) check the empty workspace, an input-independent centered catalog and a catalog based on image dimensions and compressed sizes. All score zero. The only auxiliary information is the prompt. The PNGs contain just the image header, image data and end chunks. Without measurements, even a guesser constrained to centered catalogs faces many alternatives. For example, the prior control constructs 4,489 distinct valid catalogs by varying two coordinates of 1,250 records paired with their negatives. A uniform draw even from just those possibilities has probability at most 1/4,489 of equaling any fixed target. These are negative controls, not a proof against every possible shortcut.

[Frontier evaluation and attempt details](SELF_EVAL.md) cover this version. GPT-6.3 Astra High solved all three attempts on each of two earlier pilots. The first used known times and simpler optics. The second added the missing shutter times and quadratic deflectors. This version introduces programmable deflector surfaces, a new coherent scan and revised detector, spatial mode and mechanical models. The source count, output schema and exact grading are unchanged. The two pilot budgets were 1,500 seconds each. The first test of this version allowed 600 seconds. A separate series allowed 1,200 seconds per trial on exactly the same images and prompt with the same verifier. The 600-second trials were concurrent on a busy machine. The 1,200-second trials ran sequentially. The submitted task allows 1,800 seconds. Comparing versions mixes changes to the optics and the time budget.

## Reproduction

Run from the task directory with the versions in the Dockerfile, Bash and a C++17 compiler named `c++`. The reference compiles two temporary shared libraries and otherwise uses Python. These author checks are offline.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B authoring/check_readout.py
python3 -B authoring/check_mix.py
python3 -B authoring/check_rack.py
python3 -B authoring/check_deflectors.py
python3 -B authoring/check_sky.py
python3 -B authoring/check_optics.py
python3 -B authoring/controls.py
```

To rebuild in isolation, copy the authoring directory into a fresh temporary directory and run `python3 -B authoring/build.py` there. The generator creates sibling `environment/assets` and `tests` paths. The development host reproduced the 38 PNG files and the ground-truth record byte for byte. Numerical and compression library changes can affect rendered bytes across platforms. Use the committed inputs for benchmark evaluation.
