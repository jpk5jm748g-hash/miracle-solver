# R11 premeasurement optical and signal-processing blueprint

## Baseline retained
Use the R10 six-face port-preserving relay, 4 x 4 x 3 mm reference phantom, 1 mm cells, 80 labelled ports, 450/550/650 nm sequential bands, NA 0.7 reference, nominal 35 mm major and 8 mm minor ring radii, and 512 x 512 cooled EMCCD. These are reference design inputs, not manufactured or measured specifications. Figure 1 is the byte-identical supplied image. Keep the light-tight chamber, shutter-dark calibration and separate axial relay. No generated replacement image is used.

## Exact port-level processing
`r11_port_map.csv` specifies all 80 port IDs, cell coordinates, face normal, outward sign, and seven integer red-band weights; `r11_contrasts.npz` contains the 48 x 7 source and 80 x 7 detector matrices. The electronic contrasts are computed from the same calibrated red-band acquisition, with weights 0, +1 or -1. Coordinate and port IDs are zero-based; lower-half sign is +1, upper-half sign is -1, and the central row of an odd-length tangential axis receives zero. The first four columns are unchanged from R10. The added columns are:

| Contrast | Active face pair | Weight |
|---|---|---|
| xy | x faces | lower/upper x-face sign times y-half sign |
| xz | x faces | lower/upper x-face sign times z-half sign |
| yz | y faces | lower/upper y-face sign times z-half sign |

Preserve individual images, correct gain and throughput before the signed sum, and subtract independently acquired shutter-dark references. Propagate the full contrast covariance W^T Cov(counts) W, including cross-correlations and shared blank/gain uncertainty. Never count one photon as several independent measurements. In the exact archived isotropic transport model the first seven singular modes are protected against additional spectral-norm matrix perturbations <= 7/2000. This is a model-domain certificate, not a measured manufacturing tolerance or a complete 48-mode calibration. No new optics are required for these electronic sums.

## Directional branch
Retain the separate horizontal angular scanner concept from R10. The new proof permits spatially varying known scalar extinction and continuous reciprocal phase functions of infinite angular rank if every outgoing equatorial row is isotropic, and the local scattering/extinction ratio is uniformly less than one. Verify this row condition and optical coefficients independently; calibrate angular blur, direction bins, pupil/field conjugates, throughput and port cross-talk. Infinite angular resolution is not achievable by the finite camera. If the row condition fails, the new inverse cannot be asserted. The 240 intensity channels alone have a sharp worst-case continuum obstruction, even at infinite exposure. Specify a justified finite source family or a different set of observables before claiming arbitrary 3D imaging.

## Receiver design
The new synthetic two-mode example uses the R10 damping Gamma=[[2,1/4],[1/4,2]] and output C=(1/2,1/2), with newly selected source covariance eigenvalues (1,4) in the symmetric/antisymmetric basis. In that enlarged reactive family choose R=diag(sqrt(77/32),-sqrt(77/32)); the exact normalized output objective is 32/203. This is a passive finite-mode target, not a physical ring detuning in hertz or a measured efficiency. R10's fixed-coupling, single-drive optimum remains unchanged. For the actual ring, acquire dispersive material tensors, optical tolerances, source covariance, mode normalization, and allowed geometry, then connect those inputs to a vector Maxwell problem and rigorous discretization residual. Do not substitute the abstract optimum for a fabricated optical layout.

## Acceptance gates
1. Verify port map and the shutter-dark, gain, CIC, and throughput corrections; measure covariance, not just diagonal variances.
2. Measure the phantom transport matrix and its uncertainty in the same physical units and normalization as the model. Assess rank and uncertainty for the desired source basis, not only the seven contrast directions.
3. For the directional branch, test the angular-null model and quantify angular and PSF discretization. For the ring, certify dispersive geometry and losses independently.
4. Run the blinded biological protocol from the cumulative manuscript; no biological or device measurement is supplied in R11.

This is a premeasurement schematic plus exact electronic processing blueprint, not fabrication-ready CAD, optical ray-trace or a final physical bill of materials.
