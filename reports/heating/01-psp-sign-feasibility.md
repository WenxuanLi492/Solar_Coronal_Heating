# Can Parker Solar Probe resolve a signed parallel proton flux?

**Exploratory audit · 12 December 2026 · PSP encounters 10 and 11**

**The observed sign is unresolved.** The [first discriminant in ADR-0004](../../docs/adr/0004-distinguish-cyclotron-resonant-and-stochastic-heating.md#first-observational-discriminant) asks whether protons move toward larger or smaller **parallel velocities** across the same plane. A particle count on one side of that plane and a magnetic wave at the corresponding frequency do not measure the crossing rate.

The audit starts with 144,549 scans. Of 35,698 eligible scans in the frozen subset, 7,121 have particle centres and a compatible magnetic triplet after the spacecraft interference screen. Only six pass both conservative cell checks. None of the six retains coverage when requiring at least four counts per representative bin. The broader selection leaves 18 E11 ten-minute windows for investigating a [two-point upper bound](../../docs/proton-heating-two-point-bound.md). The test would concern transport integrated between spacecraft.

Two limitations survive even with excellent counting statistics.

1. The predicted band changes substantially when the assumed proton population changes. The fit and the partial moments are different descriptions of the same observations.
2. Even perfect distributions on a single trajectory can give [opposite crossing rates with identical measured moments](../../docs/proton-heating-observability.md#even-the-sign-can-be-ambiguous). The orbit can strongly amplify the effect of an unmeasured time derivative.

## 1. What was tested

Use $z$ along the outward field and $w=v_\perp$. For $a\ge0$ supported in a velocity band and $\int a\,dz=1$, the target is $\mathcal J_a=\int a(z)\int_0^\infty F_z(z,y)\,dy\,dz$ with $y=w^2/2$. In the [three ideal models](../../docs/proton-heating-model-comparison.md#2-the-direction-of-diffusion-depends-on-the-local-gradient), a decreasing perpendicular distribution and the ordering $V_{\rm IC}<V_*<v_A$ give zero for pure perpendicular diffusion, negative for dispersive cyclotron diffusion and positive for diffusion in the outward Alfvén frame. Strict signs require active diffusion with controlled contributions across $y$. Increasing $z$ on the negative side means becoming less negative.

For feasibility only, assume a centred bi-Maxwellian core, a parallel cold proton–electron branch and the archived G7 proxies for $\mathcal R=T_\perp/T_\parallel$ and $v_A$. The [reference band](../../docs/proton-heating-model-comparison.md#4-an-analytical-example-and-a-counterexample) is

$$
z<0,\qquad \frac{1}{\sqrt{\mathcal R}(\mathcal R-1)}
<\frac{-z}{v_A}<\frac{1}{\mathcal R-1},\qquad \mathcal R>1 .
$$

The centre is the scan's L3 partial bulk velocity. The G7 core drift is not recovered here. G7 supplies a scalar core thermal speed, converted to $a_\perp=v_{\rm th,c}\sqrt{3\mathcal R/(2\mathcal R+1)}$, and a proton-only Alfvén speed using a scaled density with a floor. Holding these fixed separates geometric sensitivities. Neither a self-consistent hot dispersion relation nor the two measured derivatives of the full distribution have been established.

### Which observations enter

Use the four archived UTC days of SPAN-I SF00 v04 L2 and L3 observations and their overlapping high-rate FIELDS MAG RTN v02 records. Keep the frozen G5 open-coronal-hole mask and magnetic window. The dates are exploratory pilot coverage. They were already used by the project. No later encounter or published census criterion was changed.

| Selection or check | E10 · 20–21 Nov 2021 | E11 · 25–26 Feb 2022 |
| --- | ---: | ---: |
| Matched L2 and L3 scans | 65,795 | 78,754 |
| Time marked as a gap | 573 | 678 |
| Nominal period below two seconds | 32,787 | 58,696 |
| Members of valid G7 fits | 26,704 | 48,699 |
| Eligible on these days before the G5 subset | 25,447 | 46,990 |
| Inside G5 subset with other cuts, before checking individual membership | 21,741 | 26,752 |
| **Eligible G5 subset with individual membership** | **15,200** | **20,498** |
| Distinct fitted blocks / distinct UTC minutes | 1,389 / 906 | 1,710 / 1,120 |
| Clean MAG minute plus positive outward relative flow | 15,131 | 20,119 |
| Median $\mathcal R$ / band width in km/s in the eligible subset | 4.12 / 50.11 | 5.26 / 55.01 |

The rows comparing eligibility and membership test different cuts and are not a cumulative sequence. Adjacent scans share fits, masks and spectra. All percentages here describe sampling, with no independent-trial interpretation.

- Epochs agree exactly in TT2000 and increase strictly. The [v04 notes, pp. 9–11](https://sweap.cfa.harvard.edu/spi_data_release_notes.pdf#page=10) place time at mid-accumulation. Exclude gaps, missing accumulation and bits 0, 3, 8, 10 or 11 of either quality word. Other operational bits can be set during normal observations. A scan period of 1.748 or 3.495 s is distinct from the accumulation duration.
- Replay the [G7 membership rules](../../scripts/topology/03_run_d5_phase_space_tda_array.py#L755) in file-local blocks of 16. At least four scans must qualify. Check the same energy table, field-axis alignment, density, peak distance and shield-edge fraction. Every reconstructed block time matches the archived mean within 1 ms. Assigning every scan in the block would have added 12,795 scans to the selected denominator. Check G5 against the nearest ten-minute centre within 300 s. Fold by the low-pass radial polarity and require outward projected motion. All retained G5 polarities are negative in E10 and positive in E11.
- The L2 count sums reproduce CNTS in every scan. Recorded zeros and missing values are kept separate. An exposed zero requires a response model. The median cosine of the peak bin's motion with the partial bulk velocity is 0.989 in E10 and 0.987 in E11. This checks the sense of the look directions. It cannot validate the missing part of the distribution.

## 2. Do particle samples resolve the band?

In each scan require positive DATA and EFLUX outside the high-azimuth shield anode, with at least one eligible centre in each of $0\le w/a_\perp<1$, $1\le w/a_\perp<2$ and $2\le w/a_\perp<3$. These three intervals are a coarse diagnostic. A centre in each does not give an integral to infinity. The following first pass uses the magnetic direction reported for the particle scan and does not require a wave.

| Scans covering all three intervals | E10 | E11 | Total |
| --- | ---: | ---: | ---: |
| Positive bin centres | 14,726 | 19,961 | 34,687 |
| Require DATA at least 4 in each representative bin | 8,527 | 10,620 | 19,147 |
| Require centres in the intersection for $\mathcal R$ varied by ±10% | 13,509 | 18,925 | 32,434 |
| Require the eight grid corners inside the parallel band | 45 | 74 | 119 |
| Require the eight calibration offsets inside the parallel band | 32 | 141 | 173 |

Each row is a separate change to the centre check. Grid corners use neighbouring midpoints in log energy and linear angles, extrapolated at the edges. The systematic offsets combine both signs of 3% energy, 10° azimuth and 6° elevation from the [SWEAP uncertainty statement](https://sweap.cfa.harvard.edu/spi_data_release_notes.pdf#page=11). Test the parallel component at the eight combinations while keeping the original perpendicular bin label and bulk velocity. The instrument team conditions those scales on sufficient field of view.

Neither box specifies the instrument response or a joint confidence region. Correlated pointing errors, variation within a sweep, finite transmission and overlap between cells require forward modelling. Corners can miss extrema of a nonlinear projection. A cell that straddles the band can still constrain it statistically. Selecting positive counts favours populated cells. The counts above cannot be converted into a detection efficiency or a flux.

### How well is the band located?

As a sensitivity check substitute the ratio of the [G5 one-minute L3 partial temperatures](../../scripts/catalog/02_calibrate_and_pfss_array.py#L362) for the fitted core ratio, keeping velocity centre, field orientation and $v_A$ fixed. The median ratio falls to 2.02 in E10 and 2.78 in E11. Both ratios give a common nonempty sign band in only 162 / 15,200 and 1,891 / 20,498 scans, respectively. These are overlapping intervals, without requiring a count there. The comparison mixes population, field-of-view and averaging effects. It cannot determine which gradient is correct. A beam can also change the local gradient at fixed core ratio.

## 3. Do the same velocity samples coincide with a compatible wave?

Use a single minute-mean magnetic axis for this comparison. For each qualifying scan transform the RTN field by the inverse scalar-first spacecraft quaternion and the spacecraft-to-instrument matrix, retaining the field polarity. The rotation reproduces the measured velocity and magnetic vector components within 0.001 km/s and 0.001 nT. Orient the particle coordinate and the propagation direction outward. Use the physical positive magnetic field for the sense of gyration. For comparison, the absolute difference between the scan-field and minute-field projections of the relative bulk speed has medians of 15.0 and 12.2 km/s. Mixing those axes can shift a cell by a significant fraction of the band width.

### Conditional magnetic screen

1. Use 60 s UTC minutes with complete high-rate coverage. Reject rate below 60 Hz, steps over 1.8 median sampling periods, large endpoint gaps and values outside the validity screen. Keep [FIELDS flags](https://fields.ssl.berkeley.edu/data/) 0 and 1024. The latter labels antenna bias. Also show the zero-flag sensitivity.
2. Interpolate to a uniform grid and average the cross spectra of twelve consecutive 5 s Hann segments and three adjacent frequencies spaced by 0.2 Hz. In a right-handed basis with the third axis along the field, $\sigma=-2\,\mathrm{Im}\langle X Y^*\rangle/\langle |X|^2+|Y|^2\rangle$. The test signal $(\cos\omega t,-\sin\omega t)$ gives $+1$. Use $\sigma\ge0.7$ for the proton sense of rotation and $\sigma\le-0.7$ as the opposite-hand comparison. This sign describes wave polarization.
3. Require transverse power above four times parallel power and five times the median transverse power in 72–95% of Nyquist. Require all three frequencies to lie within 0.4–18 Hz and below 70% of Nyquist. The 18 Hz ceiling follows the [earlier G6 screen](../../scripts/catalog/04_run_closure_and_ode_array.py#L439). Test 30 Hz separately. These choices screen for compatibility and provide no false-alarm calibration.

For the cold reference let $j=-z/v_A$, $q=V_{\rm IC}/v_A$ and $M=\hat{\mathbf b}_{\rm out}\cdot(\mathbf V_p-\mathbf V_{\rm sc})/v_A>0$. Solve

$$
j=\frac{q^3}{1-q^2},\qquad
\frac{f_{\rm sc}}{f_{ci}}=1-q^2+(1/q-q)M,\qquad 0<q<1 .
$$

The same apparent proton handedness can arise from an inward ion cyclotron wave with positive signed spacecraft frequency, or an inward fast wave with negative signed spacecraft frequency. In this parallel cold model, maximizing the positive part of either competitor gives a common ceiling

$$
\frac{f_{\rm cap}}{f_{ci}}=\frac{(r^2-1)^2}{1+r^2},
\qquad \frac{2r^3}{1+r^2}=M .
$$

For $M<1$, maximize $1-r^2-M(1/r-r)$ on $0<r<1$. For $M>1$, maximize $M(r-1/r)-(r^2-1)$ on $r>1$. Both maxima vanish at the transition. Require the lower frequency of the triplet above the ceiling and all three frequencies inside the mapped band. Compare the signed Doppler relations in [Shankarappa et al., Eqs. 1–4](https://arxiv.org/html/2407.02708v1) and the cold mode calculation in [Bowen et al., section 3](https://arxiv.org/pdf/2005.11181#page=4). The ceiling excludes only these competing ideal roots. Oblique propagation, hot or multi-ion dispersion, spectral leakage and mixed waves remain possible.

For each particle centre map its own $z$ to $f_{\rm sc}$ and round to the nearest 0.2 Hz frequency. Require all three perpendicular intervals to contribute to the **same triplet in the same scan**. For a stricter frequency comparison require the same central frequency. The grid and calibration stresses check membership in the broad sign band. The frequency match still uses the nominal centre. The tests do not imply a simultaneous measurement during the entire minute.

### Spacecraft interference and results

A spinning wheel can introduce narrow spectral features in MAG. See [Bowen et al. (2020)](https://doi.org/10.1029/2020JA027813). Read the four v02 daily [F2 100 bps files](https://cdaweb.gsfc.nasa.gov/misc/NotesP.html) with wheel speeds, wheel validity and thrust flags. Bracket the minute with valid packets no more than 8 s apart. Reject reported thrust and any minute with a wheel's signed range above 0.5 revolutions/s. Remove triplet centres within 0.5 Hz of the reported absolute frequency range or its second or third harmonic. Some reported speeds jump abruptly. This sensitivity check cannot remove all spacecraft interference.

Each entry is **scans / distinct UTC minutes**. The nominal guarded match uses the common field axis, wheel exclusions, positive centres and $\sigma\ge0.7$ up to 18 Hz. Except where indicated, rows below it change one requirement at a time.

| Condition | E10 | E11 |
| --- | ---: | ---: |
| Same triplet with scan field for particles, minute field for waves, before wheel exclusions | 2,748 / 301 | 6,380 / 443 |
| Same minute field for particles and waves, before wheel exclusions | 2,691 / 290 | 6,393 / 441 |
| Also require stable telemetry | 2,227 / 246 | 5,396 / 370 |
| Also exclude wheel fundamentals | 2,079 / 240 | 5,292 / 365 |
| **Nominal guarded match, including harmonics** | **1,943 / 229** | **5,178 / 361** |
| Opposite rotation with otherwise identical criteria | 67 / 4 | 35 / 3 |
| Increase polarization threshold to 0.85 | 690 / 97 | 2,332 / 174 |
| Increase wheel margin to 1 Hz | 1,602 / 204 | 4,807 / 347 |
| Require FIELDS flags zero | 1,943 / 229 | 1,114 / 98 |
| Require the same central frequency for all three intervals | 781 / 165 | 3,662 / 340 |
| Require DATA at least 4 in each interval | 470 / 111 | 1,046 / 226 |
| Retain the same triplet under both bulk-speed shifts | 662 / 129 | 3,006 / 328 |
| Retain triplet inside the partial-moment band too | 11 / 3 | 62 / 14 |
| Quarter of the calibration offsets | 762 / 138 | 3,269 / 324 |
| Half of the calibration offsets | 120 / 51 | 772 / 210 |
| Full calibration offsets | 0 / 0 | 23 / 15 |
| Grid corners | 0 / 0 | 8 / 6 |
| **Same cells pass both grid and full offset checks** | **0 / 0** | **6 / 5** |
| Extend nominal guarded match to 30 Hz | 3,140 / 303 | 5,730 / 374 |
| Both cell checks at 30 Hz | 0 / 0 | 6 / 5 |

The bulk-speed check shifts the assumed plasma velocity along the outward axis by $\pm 0.03|\mathbf V_p-\mathbf V_{\rm sc}|$ and recomputes both the particle velocity and Doppler mapping. This varies the physical centre assumed by the model. The partial-moment comparison requires the same three frequency centres in both predicted bands, with the original particle labels held fixed. Even in the nominal comparison, neighbouring scans can match different triplets. The longest stretches with any guarded match are six and eight consecutive UTC minutes.

The six E11 scans surviving both cell checks occur in five isolated minutes on 26 February 2022. Only one scan has FIELDS flags zero. None has an all-three-interval match with DATA at least 4, an overlapping triplet under the partial-moment check, or a simultaneous G5 density derived from quasi-thermal noise (QTN). These are **separate failed checks**. They do not justify rejecting an underlying diffusion mechanism. An aperture that mixes adjacent velocities can defeat this direct cell selection while still allowing a forward response analysis.

## 4. Can the crossing rate be measured?

### Density and missing particles

Match each scan to its nearest G5 backbone centre within 30 s. These one-minute bins straddle UTC minute boundaries, so their counts differ from the MAG minute counts above. The [density construction](../../scripts/catalog/02_calibrate_and_pfss_array.py#L384) uses an alpha abundance correction to convert electron to proton density and an encounter-wide scale for SPAN-I. Electron density constrains the total charge population. It cannot independently fix the proton density in every velocity bin.

| G5 one-minute bins | E10 | E11 |
| --- | ---: | ---: |
| Touched by the eligible G5 subset | 905 | 1,128 |
| With QTN proton-density proxy | 902 | 0 |
| Touched by the nominal guarded matches | 302 | 488 |
| With QTN among these guarded matches | 302 | 0 |

The [FIELDS release 12 notice](https://fields.ssl.berkeley.edu/2022/08/release-notes-for-psp-fields-data-release-12/) documents a roughly four-day low-frequency receiver outage around E11 perihelion. In E10, the scaled SPAN-I density exceeds the QTN-derived proton density in 89 of the 302 paired bins. The 10th, median and 90th percentiles of their relative difference are −12.9%, −3.8% and +4.5%. The scaled partial density is not a lower bound on the seen population. Subtracting it and clipping negative differences to zero would give a misleading missing-mass estimate. A density alone also cannot bound a weighted energy tail.

### Temporal change can reverse the sign

Write the radial streaming speed as $v_r=U_R+\mu z$, with $|\mu|\le1$, and let $\dot r_s$ be PSP's Sun-frame radial speed. In the [one-dimensional transport example](../../docs/proton-heating-observability.md#how-accurate-must-a-steady-approximation-be), replacing a spatial derivative by the derivative along the spacecraft trajectory under stationarity gives

$$
R-R_{\rm steady}=-\frac{v_r-\dot r_s}{\dot r_s}\partial_t p .
$$

Over the candidate band the magnitude of the multiplier has the following lower bound for all field angles, conditional on the L3 velocity and G7 band proxies.

$$
K_{\min}=\frac{\max(0, |U_R-\dot r_s|-v_A/(\mathcal R-1))}{|\dot r_s|}.
$$

Check radial speed against changes in SUN_DIST over roughly ten minutes. The median absolute difference is below 0.001 km/s in both encounters. Keep both inbound and outbound scans for diagnosing sensitivity. Never join the two sides as a radial derivative through perihelion.

| Orbit diagnostic | E10 | E11 |
| --- | ---: | ---: |
| Median $K_{\min}$ in the eligible G5 subset | 11.66 | 6.20 |
| Scans with $K_{\min}>10$ there | 8,716 / 15,200 | 7,481 / 20,498 |
| Scans with radial speed below 1 km/s in magnitude | 331 | 378 |
| Median $K_{\min}$ for nominal guarded matches | 10.57 | 5.36 |
| Scans with $K_{\min}>10$ among guarded matches | 1,045 / 1,943 | 1,325 / 5,178 |

A large multiplier does not measure the temporal term or lower-bound the integrated error. A nearly steady plasma could have a small contribution. The scan alone cannot supply an independent bound. A magnetic match supplies neither that bound nor the missing perpendicular and tail fluxes.

### Can Solar Orbiter supply a second measurement?

Use only the [frozen G5 alignments](../../scripts/catalog/03_freeze_blind_masks_g5.py#L193). Recreate the individual same-polarity pairs within 2.5° of spacecraft latitude and 2° of mapped source longitude. The [G7 sector fallback](../../scripts/topology/03_run_d5_phase_space_tda_array.py#L983) can compare stream populations when the exact time windows differ. Here a particle scan must lie inside a directly matched PSP ten-minute bin. In E10 **none** of the 15,200 eligible scans does.

In E11 a geometric pair alone does not guarantee the correct time order. Let $\Delta r>0$ be the observed radial separation of the bin centres and $\Delta t=t_{\rm SolO}-t_{\rm PSP}$. Allow each endpoint ±300 s. As an exploratory travel-time check, the possible delay interval must intersect

$$
\left[\frac{\Delta r}{\max(U_{R,1},U_{R,2})},
      \frac{\Delta r}{\min(U_{R,1},U_{R,2})}\right] .
$$

This assumes average radial speed between the two G5 endpoint speeds. Widen the lower and upper speeds by factors 0.8 and 1.2 in a separate sensitivity check. Finally require an actual PAS sweep timestamp within the matched downstream bin and the delay range from the individual PSP scan. Use the [archived PAS files](../../scripts/topology/02_ingest_solo_pas_vdf_aligned.py#L31) and the [G7 availability convention](../../scripts/topology/03_run_d5_phase_space_tda_array.py#L913) of zero quality factor and total count at least 50. These [PAS metadata fields](https://swa-pas-data-user-guide.readthedocs.io/en/latest/products.html) do not guarantee a usable velocity distribution. The [timing script](../../scripts/heating/check_psp_alignment.py) counts each PSP scan once, regardless of the number of partners.

| E11 guarded matches | Geometric scans | Possible time order | Actual PAS time and endpoint speed range | Wider speed range |
| --- | ---: | ---: | ---: | ---: |
| Nominal centres | 5,165 | 3,216 | 628 | 878 |
| At least four counts | 1,034 | 702 | 191 | 297 |
| Triplet also inside the partial-moment band | 62 | 59 | 5 | 5 |
| Both cell checks | 6 | 3 | 0 | 0 |

The 628 nominal scans occupy 18 PSP bins with 52 possible Solar Orbiter bins. The five scans also satisfying the alternative band occupy **one** PSP bin. Among the six strict cell matches, three cannot have positive delay even with the timing allowance. For the rest, the lowest required mean radial speed is 4,514 km/s against a maximum endpoint speed of 495 km/s across all six. This failure concerns those pairings. The wider nominal sample still permits a study of the correspondence. No parcel identity, common potential or stationary flux tube has been demonstrated.

### Next research decision

Test whether the [two-point upper bound](../../docs/proton-heating-two-point-bound.md#3-what-could-be-rejected) can ever exclude zero across defensible source, potential, coverage and storage uncertainties for the 18 E11 windows. A negative upper bound would disfavor pure perpendicular diffusion throughout that segment under the stated assumptions. A positive upper bound does not give a positive sign. E10 offers a separate test of the density and response assumptions because co-temporal QTN exists. Neither encounter is a new holdout.

In parallel with deriving any bound, the original positive, negative and zero cases can be tested against a forward model of the actual exposure and response. Include a pair of distributions that agree on the trajectory while carrying opposite crossing rates. A method that assigns a unique sign to this pair from the spacecraft samples alone has imported an assumption. If external bounds do not separate the possibilities, report the unresolved interval and the source of the ambiguity. The signed two-dimensional heating distribution and its one-dimensional projection remain the larger objective.

## 5. Reproduction on SCC

The [particle](../../scripts/heating/psp_sign_support.py), [MAG](../../scripts/heating/psp_sign_waves.py), [joint](../../scripts/heating/psp_sign_joint.py) and [sensitivity](../../scripts/heating/psp_sign_sensitivity.py) scripts use the pre-existing private catalogue, frozen G5 masks, PFSS polarity, one-minute backbone and G7 D5 fits. Stage only the small scripts from [scripts/heating](../../scripts/heating/submit_pilot_sign.sh). With the project root, SGE allocation and scripts directory set on SCC, the following Bash sequence uses fresh output names. The fetch step retrieves only the four ancillary F2 files from NASA SPDF, checking pinned SHA-256 hashes.

```bash
set -eo pipefail
umask 077
source "$CORONAL_ROOT/activate_env.sh"
umask 077
SIGN_RUN=$(mktemp -d "$CORONAL_ROOT/runs/sign-pilot.XXXXXXXX")
export SIGN_RUN
cp "$SCRIPT_DIR"/{psp_sign_*.py,check_psp_*.py,test_*.py,submit_pilot_sign.sh} "$SIGN_RUN/"
cd "$SIGN_RUN"
chmod go-rwx ./*.py ./*.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B test_psp_sign.py
python -B test_crossing_identities.py
python -B psp_sign_sensitivity.py fetch
for stage in sampling waves joint sensitivity common
do
    qsub -sync y -P "$SGE_PROJECT" -v CORONAL_ROOT,SIGN_RUN -o /dev/null submit_pilot_sign.sh "$stage"
done
python -B check_psp_sign.py
python -B check_psp_alignment.py
find . -perm /077 -print
```

The [tests](../../scripts/heating/test_psp_sign.py) cover the band, frame convention, frequency mapping, competing-root ceiling, gap rejection, shared triplets and wheel mask. The [audit](../../scripts/heating/check_psp_sign.py) checks row counts and masks, compares the time grids and computes the orbit and density diagnostics. In the wave, joint and sensitivity summaries each array lists scan count, distinct UTC minutes, longest consecutive minute run and distinct fitted blocks. The sampling arrays instead count scans covering at least one, two or all three perpendicular intervals.

Use **common** for the common-axis comparison. **joint** and **sensitivity** preserve the earlier mixed-axis calculation for comparison. The nominal guarded result is `center_18_guard`. The strict cell check is `both_18_guard`. Only the latter requires the same cells to pass both geometric tests. The two separate count and geometry checks can be intersected by scan using the stored Boolean arrays. The 30 Hz run reproduces the 18 Hz frequency grid below its ceiling. FFT values use absolute tolerance $10^{-12}$ across processors. Spectral eligibility and all threshold decisions must agree exactly. The final permission check should print nothing. Keep all binary products, detailed summaries, logs and telemetry under the private root.
