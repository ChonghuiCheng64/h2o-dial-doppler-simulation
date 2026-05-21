# Simulation Study on the Impact of Platform-Motion-Induced Doppler Shift on Water Vapor DIAL Profiling

**Authors:** Chonghui Cheng<sup>1,†</sup>, Jiesong Deng<sup>1,†</sup>, Xifeng Cao<sup>2</sup>, Xingying Zhang<sup>2</sup>, Lu Zhang<sup>2</sup>, Sijie Chen<sup>2</sup>, Jingxin Zhang<sup>1</sup>, Wentao Xu<sup>1</sup>, Weize Li<sup>1</sup>, Liqing Lv<sup>3</sup>, Wei Zhu<sup>3</sup>, Sihan Liu<sup>4</sup>, Qiong Cao<sup>5</sup>, Changzhe Dong<sup>5</sup>, Lan Wu<sup>1</sup>, Chong Liu<sup>1</sup>, Zhen Xiang<sup>1</sup>, Xiaopeng Zhu<sup>6</sup>, Jiqiao Liu<sup>6</sup>, Weibiao Chen<sup>6</sup>, Qun Liu<sup>1,7,*</sup>, Dong Liu<sup>1,8,9,10,*</sup>

**Affiliations:**  
<sup>1</sup>State Key Laboratory of Extreme Photonics and Instrumentation, College of Optical Science and Engineering, Zhejiang University, Hangzhou 310027, China  
<sup>2</sup>The Key Laboratory of Radiometric Calibration and Validation for Environmental Satellites, National Satellite Meteorological Center (National Center for Space Weather) and Innovation Center for FengYun Meteorological Satellite (FYSIC), China Meteorological Administration (CMA), Beijing 100081, China  
<sup>3</sup>Shanghai Academy of Spaceflight Technology, China Aerospace Science and Technology Corporation, Shanghai 201109, China  
<sup>4</sup>Satellite Application Center for Ecology and Environment, Ministry of Ecology and Environment of the People's Republic of China, Beijing 100094, China  
<sup>5</sup>Shanghai Institute of Satellite Engineering, China Aerospace Science and Technology Corporation, Shanghai 201109, China  
<sup>6</sup>Shanghai Institute of Optics and Fine Mechanics, Chinese Academy of Sciences, Shanghai 201800, China  
<sup>7</sup>Ningbo Global Innovation Center,  Zhejiang University, Ningbo 315100, China
<sup>8</sup>ZJU-Hangzhou Global Scientific and Technological Innovation Center, Zhejiang University, Hangzhou 311200, China  
<sup>9</sup>Institute of Fundamental and Transdisciplinary Research, Zhejiang University, Hangzhou 311200, China  
<sup>10</sup>Zhejiang Key Laboratory of R&D and Application of Cutting-edge Scientific Instruments, Zhejiang University, Hangzhou 310027, China
<sup>†</sup>These authors contributed equally to this work.  
<sup>*</sup>Corresponding authors: Qun Liu and Dong Liu

---

## Abstract

Differential absorption lidar (DIAL) is a powerful active remote-sensing technique for retrieving high-resolution atmospheric water vapor (H<sub>2</sub>O) profiles. Yet DIAL is inherently sensitive to laser frequency stability because the retrieval depends on an accurate differential absorption cross section between an online wavelength (strong absorption) and an offline wavelength (weak absorption). The line-of-sight component of platform velocity produces a Doppler shift that moves the transmitted laser frequency relative to the theoretical absorption line, altering the calculated absorption cross sections and potentially biasing retrieved profiles. In this paper we quantify the resulting relative retrieval error, denoted *ε*<sub>N</sub>, using a simulation framework that couples a Doppler-shift forward model to a representative ~823 nm H<sub>2</sub>O DIAL configuration. The resulting bias generally increases with altitude. This behavior is mainly caused by pressure-dependent H<sub>2</sub>O line narrowing, which makes the online cross section more sensitive to the same MHz-scale Doppler shift. For typical airborne attitude errors (1°, 120 m s<sup>-1</sup>), |*ε*<sub>N</sub>| remains below 0.20 % up to 12 km, while an expanded airborne sensitivity analysis yields 1.91 % only for a fast-platform, aggressive-pointing case (250 m s<sup>-1</sup>, 5°). For spaceborne configurations (7 km s<sup>-1</sup>, 0.01–0.2 mrad pointing), |*ε*<sub>N</sub>| stays below 0.18 % up to 16 km. These results indicate that platform-motion Doppler shifts are best treated as a pointing-uncertainty-driven bias term unless the instantaneous line-of-sight geometry is independently known. The framework is general and can be straightforwardly extended to other H<sub>2</sub>O absorption bands or DIAL species.

## Keywords
water vapor DIAL; Doppler shift; platform motion; absorption cross section; Rayleigh–Doppler broadening; retrieval bias

---

## 1 Introduction

Atmospheric water vapor is a critical regulator of the Earth's radiative budget, hydrological cycle, and atmospheric dynamics, yet its spatiotemporal distribution remains a significant source of errors in climate and numerical models {Held, 2000; Sherwood, 2010}. Water vapor concentration gradients at the top of the planetary boundary layer, cloud base, inversion layer, and near the entrainment zone regulate boundary layer growth, lower-level water vapor transport, convection initiation, and free tropospheric radiative feedback. These science questions require water-vapor profiles with much finer vertical detail and smaller systematic error than many global observing systems can provide, a need also emphasized in spaceborne and planetary-boundary-layer observing priorities {National Academies, 2018; Teixeira, 2021}. Passive infrared sounders such as AIRS, CrIS, and IASI provide broad coverage, but their water-vapor retrievals are typically limited to about 2–3 km vertical resolution and ~10% accuracy under clear-sky conditions, with dependence on prior temperature and humidity profiles {Barton-Grimley, 2024}. Differential absorption lidar (DIAL), which directly targets selected H<sub>2</sub>O absorption lines with active online/offline measurements, is one of the few techniques with a clear path toward such high-vertical-resolution, high-accuracy profiling.

H<sub>2</sub>O DIAL has progressed from ground-based and airborne demonstrations toward spaceborne mission concepts. Ground-based systems have resolved boundary-layer water-vapor variability with high temporal and vertical resolution {Wulfmeyer, 1998; Bösenberg, 1998; Spuler, 2015; Späth, 2016}, and airborne instruments such as LASE, LEANDRE II, WALES, and HALO have demonstrated tropospheric profiling with accuracies better than about 6% or 0.01 g kg<sup>-1</sup> in relevant conditions {Ehret, 1993; Browell, 1998; Bruneau, 2001; Wirth, 2009; Behrendt, 2007; Carroll, 2022}. Recent 823 nm spaceborne H<sub>2</sub>O DIAL sensitivity studies use <5% as a threshold and <2% as a baseline systematic-error target for lower-tropospheric observing {Di Girolamo, 2008; Nehrir, 2017; Di Girolamo, 2018; Barton-Grimley, 2024}. These tight margins have motivated detailed analyses of random noise, atmospheric-state uncertainty, laser frequency stability, linewidth, spectral purity, Rayleigh–Doppler (RD) broadening, and Rayleigh/Mie backscatter partitioning. Several of these terms already reach percent-level magnitudes: ±5 MHz laser center-frequency uncertainty can approach 3% in the upper troposphere and residual RD correction uncertainty is expected to remain at about 1–2% after correction, although uncorrected RD effects can exceed 20% near sharp molecular-to-aerosol/cloud backscatter transitions {Ansmann, 1985; Ansmann, 1987; Ismail, 1989; Späth, 2020; Barton-Grimley, 2024}.

Platform-motion-induced Doppler shift is a related error source whose impact depends on the retrieval geometry and absorption-line shape. Because DIAL retrievals depend on the differential absorption cross section Δ*σ*, a line-of-sight velocity component shifts the transmitted laser frequency relative to the atmospheric absorption line and changes the sampled online/offline cross sections {Schotland, 1974; Späth, 2013}. Related IPDA CO<sub>2</sub> retrieval studies have treated platform, pointing, and instrument systematics in column measurements {Cheng, 2025; Wang, 2024}; one simulated spaceborne lidar pointing misalignment of 0.067 mrad caused about 0.30 ppm, or 0.072%, XCO<sub>2</sub> bias {Cao, 2022}. For H<sub>2</sub>O DIAL profiling, the problem is altitude dependent because pressure broadening weakens rapidly with height, narrowing the H<sub>2</sub>O line and steepening the local online spectral slope. This study therefore quantifies how MHz-scale platform-motion shifts propagate through pressure-dependent H<sub>2</sub>O line shapes and RD-broadened effective online cross sections into altitude-resolved retrieval bias for a representative ~823 nm DIAL design.

This paper is organized as follows. The Materials and Methods section describes the DIAL principle, the atmosphere and cross-section model, the Doppler-shift forward model and overall simulation framework, the RD broadening correction, and the error-propagation formulation. The Results section presents the cross-section sensitivity to frequency offset, the airborne and spaceborne *ε*<sub>N</sub>(*z*) profiles, the global 6 km diagnostic, and the Rayleigh-fraction sensitivity test. The Discussion interprets the spectroscopic mechanism, its generality to other H<sub>2</sub>O lines, the role of RD broadening, and the practical implications for airborne and spaceborne regimes.

---

## 2 Materials and Methods

### 2.1 Water Vapor DIAL Principle

The DIAL technique exploits the wavelength-dependent absorption of atmospheric gases to isolate their concentration signals. A short laser pulse is transmitted at two carefully selected wavelengths: an online wavelength *ν*<sub>on</sub> positioned at a strong H<sub>2</sub>O absorption line, and an offline wavelength *ν*<sub>off</sub> placed in a nearby region of weak absorption. Because aerosol and molecular backscatter are much less wavelength-sensitive than molecular absorption, the two-wavelength differencing scheme effectively cancels height-dependent variations in aerosol backscatter, leaving behind only the frequency-dependent absorption signature of water vapor. Under the standard single-scattering and narrow-band approximations, and assuming that the online/offline backscatter coefficients are nearly equal, the number density of water vapor at altitude *z* is retrieved from the normalized ratio of on/off backscatter signals by Equation [EQREF:eq-dial-retrieval] {Bösenberg, 1998; Schotland, 1974}.

$$
N_{\mathrm{H_2O}}(z) \;=\; \frac{1}{2\,\Delta\sigma(z)}\,\frac{d}{dz}\,\ln\!\left[\frac{P_{\mathrm{off}}(z)}{P_{\mathrm{on}}(z)}\right],
\tag{1}
$$
[EQUATION:eq-dial-retrieval]

where Δ*σ*(*z*) = *σ*<sub>on</sub>(*z*) − *σ*<sub>off</sub>(*z*) is the differential absorption cross section. The logarithmic ratio in Equation [EQREF:eq-dial-retrieval] isolates the height derivative of the differential two-way atmospheric transmission, which is proportional to the local water vapor number density. The retrieved concentration is inversely proportional to Δ*σ*—the difference in absorption strength between the two wavelengths. For this differencing to be effective, online and offline wavelengths are chosen sufficiently close that molecular and Rayleigh backscatter coefficients are nearly equal, allowing them to cancel in the ratio.

Because the retrieval depends critically on Δ*σ*, any perturbation in the differential absorption cross section maps into a relative retrieval bias:

$$
\frac{N_0(z) - N_D(z)}{N_D(z)} \;=\; \frac{\Delta\sigma_D(z)}{\Delta\sigma_0(z)} - 1
\;\equiv\; \varepsilon_N(z),
\tag{2}
$$
[EQUATION:eq-relative-retrieval-error]

where *N*<sub>0</sub> denotes the retrieval that would be obtained using the nominal zero-shift differential cross section Δ*σ*<sub>0</sub>, and *N*<sub>D</sub> denotes the Doppler-consistent retrieval using the actual shifted differential cross section Δ*σ*<sub>D</sub>. Equation [EQREF:eq-relative-retrieval-error] follows by taking the ratio of two retrievals that share the same measured logarithmic on/off signal derivative but use different effective differential cross sections. With this convention, positive *ε*<sub>N</sub> means that using the nominal zero-shift cross section would overestimate the Doppler-consistent water-vapor concentration. The relative retrieval bias *ε*<sub>N</sub>(*z*) is the central quantity evaluated in this work.

The selected online/offline pair is chosen as a representative ~823 nm H<sub>2</sub>O DIAL case because it lies close to the wavelength region evaluated in a recent space-based water-vapor DIAL sensitivity study {Barton-Grimley, 2024}. Anchoring the wavelength choice to this representative spaceborne configuration allows the Doppler-shift–induced perturbation of the effective differential absorption cross section, quantified in the present work, to be interpreted directly in the context of an established space-based H<sub>2</sub>O DIAL design. The detailed spectral parameters, atmospheric profiles, and Doppler-shift implementation are introduced in the following subsections, where the direct retrieval bias induced by platform motion is quantified.

### 2.2 Atmospheric Model and H<sub>2</sub>O Cross-Section Look-Up Table

Pressure *p*(*z*) and temperature *T*(*z*) are taken from the U.S. Standard Atmosphere and interpolated onto a uniform 0.3 km altitude grid spanning 0–40 km (134 levels). These profiles define the layer-dependent atmospheric state used to select the H<sub>2</sub>O absorption cross sections. A nominal water-vapor number density profile from the U.S. Standard Atmosphere is also adopted so that the simulator can produce a complete DIAL retrieval, but it does not enter the error metric: by Equation [EQREF:eq-relative-retrieval-error], the relative error *ε*<sub>N</sub>(*z*) evaluated in this work depends only on the Doppler-induced perturbation of the differential absorption cross section Δ*σ*, and is therefore independent of the assumed water-vapor profile.

Water-vapor absorption cross sections are obtained from a precomputed line-by-line HITRAN-based Py4CAtS look-up table (LUT) {Gordon, 2022; Schreier, 2019}. The LUT has dimensions of 45 pressure levels × 300 temperature levels × 64866 wavenumber samples, spanning pressures of 10–10<sup>5</sup> Pa and temperatures of 170–319.5 K. To resolve MHz-scale platform-motion Doppler shifts, the stored spectral grid consists of two high-resolution windows around the online and offline wavelengths (12151.3997–12152.2403 cm<sup>-1</sup> and 12153.9749–12153.9776 cm<sup>-1</sup>), with a target wavenumber spacing of 1.30 × 10<sup>-5</sup> cm<sup>-1</sup>, corresponding to about 0.390 MHz. This sub-MHz spectral sampling reduces discretization artifacts in the local cross-section slope near the online wavelength. The LUT uses Voigt line shapes and therefore intrinsically incorporates molecular Doppler broadening, pressure broadening, and pressure-induced line shifts as captured by the HITRAN line parameters. For each altitude layer *z*, *σ*<sub>on</sub>(*ν*, *z*) and *σ*<sub>off</sub>(*ν*, *z*) are obtained by linear interpolation in pressure, temperature, and wavenumber at *ν*<sub>on</sub> + Δ*ν* and *ν*<sub>off</sub> + Δ*ν*, with Δ*ν* = 0 for the nominal cross sections and Δ*ν* equal to the platform-motion-induced Doppler shift for the perturbed cross sections. The extracted online frequency-offset axis used for error propagation is sampled at 1 MHz resolution over ±200 MHz, which spans all platform-motion Doppler shifts considered in this study. The offline window is narrower, corresponding to approximately ±40.5 MHz about the offline center; for the largest airborne shift (52.96 MHz), the shifted offline wavelength falls slightly outside the stored offline window and is assigned the nearest stored boundary value. This boundary treatment has negligible influence on the reported results because the offline channel is weak and spectrally flat: the offline-only contribution is below 0.02 percentage points in maximum |*ε*<sub>N</sub>|, and the difference between the full shifted calculation and an online-only calculation is below 0.002 percentage points for the largest airborne case. The offline channel is therefore retained in the direct Doppler-bias calculation while its limited frequency sensitivity is explicitly diagnosed in the Results section.

[REF:fig-wide-spectrum] provides the broad spectral context for the selected water-vapor DIAL wavelength pair. At *p* = 1013.25 hPa and *T* = 300 K, the H<sub>2</sub>O absorption spectrum over 700–1000 nm contains multiple near-infrared absorption bands, with the strongest features in the 900–960 nm region. The inset expands the neighborhood of the present online/offline pair near 823 nm, showing that the two wavelengths sample a local H<sub>2</sub>O absorption feature used in the subsequent Doppler-sensitivity analysis. This figure is intended as a standard-condition spectral overview; the altitude-dependent line-shape evolution around the selected online wavelength is examined separately in subsequent sections.

### 2.3 Doppler Shift Modeling and Simulation Framework

[REF:fig-simulation-framework] summarizes the numerical workflow used in this study. Platform-motion parameters, DIAL wavelength settings, the standard atmospheric profile, and the HITRAN-based H<sub>2</sub>O cross-section LUT are treated as independent inputs. The platform-Doppler module converts velocity and pointing geometry into an equivalent frequency shift Δ*ν*, while the cross-section module extracts the nominal and shifted online/offline cross sections at the atmospheric pressure and temperature of each altitude layer. The Rayleigh–Doppler treatment described in the next subsection is used as the default effective-cross-section model, with the single-frequency case retained only for sensitivity comparison. The resulting nominal and shifted differential cross sections, Δ*σ*<sub>0</sub>(*z*) and Δ*σ*<sub>D</sub>(*z*), are then passed to the error-propagation module. Equation [EQREF:eq-relative-retrieval-error] is evaluated layer by layer to obtain *ε*<sub>N</sub>(*z*), while the reciprocal ratio defines the multiplicative correction factor *C*(*z*) = Δ*σ*<sub>0</sub>(*z*)/Δ*σ*<sub>D</sub>(*z*) when the instantaneous LOS geometry is known.

[REF:fig-doppler-geometry] details the geometric origin of the platform-motion-induced Doppler shift used in the forward-model module. Only the platform velocity component projected onto the laser line of sight contributes to the frequency displacement experienced by the backscattered signal, so the effective pointing angle should be interpreted as an along-track LOS projection. This geometry links platform motion to the frequency offsets applied to the H<sub>2</sub>O cross-section LUT and provides the physical basis for Equations [EQREF:eq-round-trip-doppler-shift]–[EQREF:eq-spaceborne-los-velocity]. In this study Δ*ν* is defined as the effective positive frequency displacement used for the sensitivity calculations; reversing the LOS velocity would reverse the sign of the bias while leaving the magnitude of the response nearly unchanged for the small shifts considered here.

For a two-way path the round-trip Doppler shift is

$$
\Delta \nu \;=\; \frac{2 v_{\mathrm{LOS}}}{c}\, \nu_0,
\tag{3}
$$
[EQUATION:eq-round-trip-doppler-shift]

where *ν*<sub>0</sub> is the laser center frequency and *c* is the speed of light. The LOS velocity component *v*<sub>LOS</sub> depends on the platform-specific geometry. For an airborne platform flying approximately horizontally and viewing near nadir, *α* is defined as the effective along-track departure of the laser LOS from exact nadir. Attitude errors, beam-steering offsets, and laser-mounting misalignment can therefore be represented by

$$
v_{\mathrm{LOS,\,airborne}} \;=\; v\,\sin\alpha,
\tag{4}
$$
[EQUATION:eq-airborne-los-velocity]

with *v* the aircraft horizontal speed. For a spaceborne, near-nadir-pointing DIAL, *θ* is treated as the along-track pointing offset, or equivalently the small-angle LOS projection onto the orbital-velocity direction. The dominant velocity projection is then

$$
v_{\mathrm{LOS,\,spaceborne}}  \;=\; v\,\sin\theta \;\approx\; v\,\theta \quad (\theta \ll 1\ \mathrm{rad}).
\tag{5}
$$
[EQUATION:eq-spaceborne-los-velocity]

We evaluate the airborne case for *v* ∈ (50, 100, 120, 150, 200, 250) m s<sup>-1</sup> and *α* ∈ (0.5°, 1°, 2°, 5°), spanning slow to fast airborne operation and typical to aggressive attitude or pointing excursions. The spaceborne case is evaluated for *v* = 7 km s<sup>-1</sup> and *θ* ∈ (0.01, 0.05, 0.1, 0.2) mrad, representing nominal to degraded along-track pointing offsets for a near-Earth-orbit platform. The quantitative results reported below are generated from the explicit parameter ranges listed above.

### 2.4 Rayleigh–Doppler Broadening of the Backscattered Spectrum

Equation [EQREF:eq-dial-retrieval] implicitly assumes that the absorption cross section is sampled at a single laser frequency. In reality, even for a perfectly monochromatic transmitted pulse, the molecularly Rayleigh-backscattered return is Doppler-broadened by the thermal motion of the air molecules from which it scatters. This Rayleigh–Doppler (RD) effect is distinct from the platform-motion-induced bulk frequency shift described above: platform motion shifts the laser center frequency relative to the absorption line, whereas RD broadening changes the spectral distribution of the molecular backscattered return. The DIAL receiver therefore senses an *effective* cross section obtained by averaging the absorption line shape over the broadened return spectrum {Ansmann, 1985; Ansmann, 1987; Ismail, 1989}:

$$
\sigma_{\mathrm{on,\,eff}}(\nu_0, z)
= \int \sigma_{\mathrm{on}}(\nu', z)\, G\!\left(\nu_0 - \nu';\, \sigma_{\mathrm{RD}}(z)\right) d\nu',
\tag{6}
$$
[EQUATION:eq-rd-effective-cross-section]
$$
\sigma_{\mathrm{RD}}(z) \;=\; \frac{2\nu_0}{c}\,\sqrt{\frac{R\,T(z)}{M_{\mathrm{air}}}},
\tag{7}
$$
[EQUATION:eq-rd-standard-deviation]

where *G*(·; *σ*<sub>RD</sub>) is a normalized Gaussian with standard deviation *σ*<sub>RD</sub>, and *R* = 8.314 J mol<sup>-1</sup> K<sup>-1</sup> and *M*<sub>air</sub> = 0.02897 kg mol<sup>-1</sup> are the universal gas constant and the dry-air molar mass, respectively. The factor of 2 arises because Equation [EQREF:eq-rd-standard-deviation] accounts for the round-trip Doppler shift seen by a thermally moving scatterer in the backward direction. For the present 823 nm system, *σ*<sub>RD</sub> ≈ 699 MHz (FWHM ≈ 1646 MHz) at the surface (*T* = 288 K) and decreases to *σ*<sub>RD</sub> ≈ 606 MHz (FWHM ≈ 1427 MHz) at 12 km altitude (*T* ≈ 217 K). These widths are comparable to and even exceed the H<sub>2</sub>O line FWHM at high altitudes where pressure broadening is weak, so the RD convolution can substantially modify the effective online cross section.

In the Doppler-shifted calculations, the convolution center is moved from *ν*<sub>on</sub> to *ν*<sub>on</sub> + Δ*ν*, so that the RD-broadened effective online cross section is evaluated consistently for both the nominal and shifted cases. Because the offline wavelength lies in a weak and spectrally flat absorption region over the RD kernel width, applying the same convolution changes *σ*<sub>off</sub> negligibly; therefore, the offline channel is left unconvolved in this simplified sensitivity treatment.

To test the sensitivity to Rayleigh/Mie spectral partitioning, we define the Rayleigh spectral fraction *f*<sub>R</sub> as the fraction of the received online signal treated as molecular Rayleigh-backscattered return with RD broadening. The remaining fraction, 1 − *f*<sub>R</sub>, is treated as a narrow-spectrum particle-dominated return from aerosol or cloud backscatter. The mixed effective online cross section is therefore approximated as *σ*<sub>on,eff</sub> = *f*<sub>R</sub>*σ*<sub>on,RD</sub> + (1 − *f*<sub>R</sub>)*σ*<sub>on,narrow</sub>, with *f*<sub>R</sub> = 1 representing the molecular-return-dominated RD limit used as the default in the main results.

Equation [EQREF:eq-rd-effective-cross-section] is implemented numerically by extracting *σ*<sub>on</sub>(*ν*, *z*) on a wide ±3500 MHz grid at 1 MHz resolution, applying a Gaussian filter with standard deviation *σ*<sub>RD</sub>(*z*), and extracting the central ±200 MHz window for use in subsequent error-propagation calculations. The ±3500 MHz corresponds to roughly five RD standard deviations for the 823 nm return, which is sufficient to contain the Gaussian kernel used in the convolution. Because the absorption line shape and *σ*<sub>RD</sub> both vary with the local atmospheric state, the RD convolution is repeated independently at each altitude layer.

### 2.5 Error Propagation

For each altitude layer, the nominal and Doppler-shifted differential absorption cross sections are defined as

$$
\Delta\sigma_0(z) \;=\; \sigma_{\mathrm{on,\,eff}}(\nu_{\mathrm{on}}, z) - \sigma_{\mathrm{off}}(\nu_{\mathrm{off}}, z),
\tag{8}
$$
[EQUATION:eq-nominal-differential-cross-section]

$$
\Delta\sigma_D(z) \;=\; \sigma_{\mathrm{on,\,eff}}(\nu_{\mathrm{on}}+\Delta\nu, z) - \sigma_{\mathrm{off}}(\nu_{\mathrm{off}}+\Delta\nu, z).
\tag{9}
$$
[EQUATION:eq-doppler-shifted-differential-cross-section]

Substituting these quantities into Equation [EQREF:eq-relative-retrieval-error] gives the altitude-resolved Doppler-induced relative retrieval bias evaluated in this study. When the instantaneous platform velocity and LOS geometry are known, the reciprocal ratio can also be interpreted as a multiplicative correction factor under known LOS geometry,

$$
C(z) \;=\; \frac{\Delta\sigma_0(z)}{\Delta\sigma_D(z)}.
\tag{10}
$$
[EQUATION:eq-correction-factor]

In practice, this correction is only applicable when the actual LOS geometry is known with sufficient accuracy. Otherwise, especially for nadir-viewing spaceborne operation, the evaluated pointing offsets are more naturally treated as uncertainty or misalignment scenarios rather than as routinely correctable quantities.

---

## 3 Results

### 3.1 Sensitivity of the H<sub>2</sub>O Cross Section to Frequency Shift

The DIAL differential cross section contains both online and offline contributions, but their Doppler sensitivities are highly asymmetric for the wavelength pair considered here. A channel-separation test, in which the online and offline wavelengths were Doppler-shifted separately, shows that the offline-only contribution remains only about 0.7–1.1 % of the full Doppler-shift response across the evaluated airborne and spaceborne cases ([REF:tab-channel-separation]). Therefore, the following spectral-sensitivity analysis focuses primarily on the online channel.

[CAPTION:tab-channel-separation:Table] Online/offline channel-separation diagnostic. Maximum |*ε*<sub>N</sub>| (%) obtained when both channels are Doppler-shifted (full shift), only the online channel is shifted, or only the offline channel is shifted. Values are computed with the Rayleigh–Doppler-broadened LUT over the same altitude ranges used in the main text.

| Case                                                  | Δ*ν* (MHz) | Full shift (%) | Online-only (%) | Offline-only (%) | Offline/full (%) |
| ----------------------------------------------------- | ---------: | -------------: | --------------: | ---------------: | ---------------: |
| Airborne: *v* = 120 m s<sup>-1</sup>, *α* = 1°        |      5.090 |          0.193 |           0.193 |          0.00195 |            1.008 |
| Airborne: *v* = 250 m s<sup>-1</sup>, *α* = 5°        |     52.955 |          1.908 |           1.906 |           0.0183 |            0.959 |
| Spaceborne: *v* = 7 km s<sup>-1</sup>, *θ* = 0.1 mrad |      1.701 |          0.088 |           0.088 |         0.000647 |            0.734 |
| Spaceborne: *v* = 7 km s<sup>-1</sup>, *θ* = 0.2 mrad |      3.403 |          0.176 |           0.176 |          0.00130 |            0.740 |

[REF:fig-local-cross-section] shows the H<sub>2</sub>O absorption cross section in the vicinity of the chosen online wavelength for four representative altitudes (0, 4, 8, and 12 km). Unlike the broad standard-condition overview in [REF:fig-wide-spectrum], this analysis uses the pressure and temperature states of the altitude profile and focuses on the narrow spectral region that controls the Doppler-induced perturbation. The left panel displays a wide spectral window of ±0.15 cm<sup>-1</sup> around the online wavenumber and shows the full line shape evolution with altitude: at the surface, pressure broadening produces a broad, smooth Voigt profile with FWHM of several GHz, while at 12 km altitude the line is markedly narrower and exhibits clear individual rotational structure. The dashed vertical line marks the online wavenumber, which sits at the line peak under surface pressure conditions but lies on the high-frequency wing of the (slightly pressure-shifted) line at higher altitudes—a manifestation of the HITRAN pressure-induced line-shift coefficient.

The right panel zooms into the ±200 MHz window relevant to platform-motion Doppler shifts. At low altitude the cross section near *ν*<sub>on</sub> varies only weakly with frequency offset, while at 12 km the slope across ±200 MHz is much steeper. This altitude-dependent slope is the principal driver of the altitude dependence of *ε*<sub>N</sub>: a fixed Δ*ν* produces a much larger fractional change in *σ*<sub>on</sub> at high altitudes, where the line is narrow, than at low altitudes, where the line is broad.

[REF:fig-pt-sensitivity] further resolves this sensitivity in pressure-temperature space. Here the local sensitivity is defined as $S_{\sigma}(p,T)=|(1/\sigma_{\mathrm{on}})\,\partial\sigma_{\mathrm{on}}/\partial\nu|$, and represents the relative online cross-section response to a unit frequency shift. Pressure-slice and temperature-slice spectra show that the local slope around the online frequency steepens as pressure decreases and, to a lesser extent, varies with temperature through Doppler and pressure-broadening changes. The corresponding pressure-temperature maps show that the largest local sensitivity and absolute cross-section perturbations occur under low-pressure conditions, which explains why high-altitude and high-elevation environments are more susceptible to platform-motion frequency shifts.

[REF:fig-delta-sigma-response] then shows the corresponding finite-shift response of the differential absorption cross section, expressed as $ε_{Δσ}(Δν) = (Δσ_{\text{D}} − Δσ_0)/|Δσ_0|$, at altitudes from 0 to 12 km. The slope of each curve at Δ*ν* = 0 measures the local frequency sensitivity of Δ*σ*, while the finite value at a given Δ*ν* indicates the cross-section perturbation that is propagated into the retrieval error. As expected, sensitivity grows monotonically with altitude: the same 30 MHz Doppler shift produces a fractional Δ*σ* change of ~0.23 % at the surface but ~1.11 % at 12 km. Because Δ*σ*<sub>0</sub> is positive for the selected wavelength pair, Equation [EQREF:eq-relative-retrieval-error] gives *ε*<sub>N</sub>(*z*) with the same sign as this relative Δ*σ* perturbation.

### 3.2 Airborne Scenario

[REF:tab-airborne-doppler-shifts] lists the platform-motion Doppler shifts Δ*ν* computed from Equations [EQREF:eq-round-trip-doppler-shift] and [EQREF:eq-airborne-los-velocity] for the six aircraft speeds (50–250 m s<sup>-1</sup>) and four effective LOS angles (0.5°, 1°, 2°, 5°) considered. The shifts span 1.1 MHz (slowest aircraft, smallest LOS angle) to 53.0 MHz (fastest aircraft, 5°). The smaller angles represent modest pointing or attitude departures of the type that can arise from aircraft attitude, beam-steering, or instrument-alignment uncertainties in airborne lidar measurements {Gurvich, 2017}, whereas 5° is retained as an aggressive bounding case associated with sustained roll, pitch, or laser-mounting misalignment.

[CAPTION:tab-airborne-doppler-shifts:Table] Airborne platform-motion-induced Doppler shifts Δ*ν* (MHz) computed from Equation [EQREF:eq-round-trip-doppler-shift] with *v*<sub>LOS</sub> = *v* sin*α*.

| *α* (°) | Δ*ν*<sub>50 m/s</sub> (MHz) | Δ*ν*<sub>100 m/s</sub> (MHz) | Δ*ν*<sub>120 m/s</sub> (MHz) | Δ*ν*<sub>150 m/s</sub> (MHz) | Δ*ν*<sub>200 m/s</sub> (MHz) | Δ*ν*<sub>250 m/s</sub> (MHz) |
| ------- | --------------------------- | ---------------------------- | ---------------------------- | ---------------------------- | ---------------------------- | ---------------------------- |
| 0.5     | 1.06                        | 2.12                         | 2.55                         | 3.18                         | 4.24                         | 5.30                         |
| 1       | 2.12                        | 4.24                         | 5.09                         | 6.36                         | 8.48                         | 10.60                        |
| 2       | 4.24                        | 8.48                         | 10.18                        | 12.72                        | 16.96                        | 21.20                        |
| 5       | 10.59                       | 21.18                        | 25.42                        | 31.77                        | 42.36                        | 52.96                        |

[REF:fig-airborne-error] shows *ε*<sub>N</sub>(*z*) for four representative airborne speeds (50, 100, 200, and 250 m s<sup>-1</sup>) and the four *α* values, after the RD broadening correction has been applied. All curves are positive because the chosen online wavelength sits on the rising edge of the (slightly pressure-shifted) line at altitude, so a positive Δ*ν* moves the laser toward a higher-cross-section part of the local line shape. This increases Δ*σ*<sub>D</sub> above Δ*σ*<sub>0</sub>, meaning that a retrieval using the nominal zero-shift cross section would overestimate the Doppler-consistent water-vapor concentration. The error magnitude grows monotonically over the 0–12 km range and increases nearly linearly with both *v* and *α*, reflecting the altitude-dependent spectral slope discussed above.

For the nominal *v* = 120 m s<sup>-1</sup> case, |*ε*<sub>N</sub>| at 12 km reaches 0.097 % for *α* = 0.5° and 0.944 % for *α* = 5°. Across the full parameter sweep ([REF:tab-airborne-max-error]), the largest |*ε*<sub>N</sub>| over 0–12 km ranges from 0.040 % (*v* = 50 m s<sup>-1</sup>, *α* = 0.5°) to 1.908 % (*v* = 250 m s<sup>-1</sup>, *α* = 5°). Thus, the airborne Doppler-shift bias remains below the percent level for moderate speed and pointing departures, but can approach 2 % under the fastest and most strongly misaligned case considered. The approximate linearity with Δ*ν* is expected for the small frequency perturbations considered here, while the altitude dependence follows from reduced pressure broadening and the resulting steepening of the local absorption-line slope. As a representative profile-level absolute-error estimate, the moderate case *v* = 150 m s<sup>-1</sup> and *α* = 2° gives *ε*<sub>N</sub> = 0.228 % at 6 km in the standard atmosphere; with a local H<sub>2</sub>O dry-air mixing ratio of 926.2 ppmv, this corresponds to an absolute H<sub>2</sub>O mixing-ratio bias of about 2.11 ppmv.

[CAPTION:tab-airborne-max-error:Table] Maximum |*ε*<sub>N</sub>| (%) over 0–12 km for the airborne scenarios; columns denote aircraft speed in m s<sup>-1</sup>.

| *α* (°) | \|*ε*<sub>N</sub>\|<sub>50 m/s</sub> (%) | \|*ε*<sub>N</sub>\|<sub>100 m/s</sub> (%) | \|*ε*<sub>N</sub>\|<sub>120 m/s</sub> (%) | \|*ε*<sub>N</sub>\|<sub>150 m/s</sub> (%) | \|*ε*<sub>N</sub>\|<sub>200 m/s</sub> (%) | \|*ε*<sub>N</sub>\|<sub>250 m/s</sub> (%) |
| ------- | ---------------------------------------- | ----------------------------------------- | ----------------------------------------- | ----------------------------------------- | ----------------------------------------- | ----------------------------------------- |
| 0.5     | 0.040                                    | 0.081                                     | 0.097                                     | 0.121                                     | 0.161                                     | 0.201                                     |
| 1       | 0.081                                    | 0.161                                     | 0.193                                     | 0.241                                     | 0.321                                     | 0.400                                     |
| 2       | 0.161                                    | 0.321                                     | 0.384                                     | 0.479                                     | 0.636                                     | 0.791                                     |
| 5       | 0.400                                    | 0.790                                     | 0.944                                     | 1.172                                     | 1.545                                     | 1.908                                     |

### 3.3 Spaceborne Scenario

[REF:tab-spaceborne-summary] lists the spaceborne Doppler shifts for *v* = 7 km s<sup>-1</sup> and four representative along-track pointing offsets *θ*. Because the orbital velocity is large, even sub-mrad offsets generate MHz-scale frequency shifts, making pointing knowledge an important part of the spaceborne lidar error budget {Amediek, 2017}: Δ*ν* is 0.17 MHz at *θ* = 0.01 mrad and increases to 3.40 MHz at *θ* = 0.2 mrad.

[CAPTION:tab-spaceborne-summary:Table] Spaceborne platform-motion-induced Doppler shifts Δ*ν* and the corresponding maximum |*ε*<sub>N</sub>| over 0–16 km for *v* = 7 km s<sup>-1</sup>; *θ* denotes the along-track pointing offset.

| *θ* (mrad) | Δ*ν* (MHz) | max \|*ε*<sub>N</sub>\| (%) |
| ---------- | ---------- | --------------------------- |
| 0.01       | 0.17       | 0.009                       |
| 0.05       | 0.85       | 0.044                       |
| 0.10       | 1.70       | 0.088                       |
| 0.20       | 3.40       | 0.176                       |

[REF:fig-spaceborne-error] summarizes the corresponding spaceborne *ε*<sub>N</sub>(*z*) profiles and their scaling with pointing offset, again after the RD correction. The left panel shows the vertical profiles over the 0–16 km profiling range. As in the airborne case, all profiles are positive for positive Δ*ν* because the shifted online frequency samples a larger differential absorption cross section than the nominal case. The error magnitude grows monotonically with altitude, following the reduced pressure broadening and steeper local absorption-line slope at lower pressure. The right panel reports the maximum |*ε*<sub>N</sub>| over the same altitude range as a function of *θ* and the corresponding Δ*ν*, showing the nearly proportional scaling expected for a representative low-Earth-orbit speed. The largest pointing-offset case considered here, *θ* = 0.2 mrad, reaches a maximum |*ε*<sub>N</sub>| of 0.176 % at 16 km, while *θ* = 0.1 mrad produces 0.088 %.

### 3.4 Effect of Rayleigh–Doppler Broadening

The RD convolution acts as a spectral averaging operator on *σ*<sub>on</sub>(*ν*) over a roughly 1.5 GHz Gaussian window, comparable to or larger than the H<sub>2</sub>O line width at high altitudes. It therefore changes both the nominal differential cross section Δ*σ*<sub>0</sub> and the local online slope that controls the response to Δ*ν*. For the present 823 nm configuration, RD broadening reduces |Δ*σ*<sub>0</sub>| by 4.707 % at the surface and by 15.748 % at 12 km, reflecting the increasing importance of spectral averaging as pressure broadening weakens.

This smoothing also reduces the Doppler sensitivity in the tested cases. In the high-end airborne case (*v* = 250 m s<sup>-1</sup>, *α* = 5°), the maximum |*ε*<sub>N</sub>| over 0–12 km decreases from 3.84 % with the single-frequency LUT to 1.91 % with RD broadening. In the representative spaceborne case (*v* = 7 km s<sup>-1</sup>, *θ* = 0.1 mrad), the corresponding 0–16 km maximum decreases from 0.214 % to 0.088 %. Thus, for the present line choice and RD receiver model, the single-frequency approximation gives a conservative sensitivity estimate by roughly a factor of two.

[REF:fig-rayleigh-fraction] further tests how the maximum |*ε*<sub>N</sub>| changes when the effective online cross section is represented as a weighted mixture of an RD-broadened molecular component and a narrow particle-like component. Decreasing *f*<sub>R</sub> from 1.00 to 0.25 increases the maximum |*ε*<sub>N</sub>| from 0.193 % to 0.342 % for the representative airborne case (*v* = 120 m s<sup>-1</sup>, *α* = 1°) and from 1.908 % to 3.417 % for the high-end airborne case (*v* = 250 m s<sup>-1</sup>, *α* = 5°). The corresponding spaceborne increases are from 0.088 % to 0.187 % for *θ* = 0.1 mrad and from 0.176 % to 0.374 % for *θ* = 0.2 mrad. Unless otherwise stated, the RD-broadened results reported in this study use *f*<sub>R</sub> = 1.

### 3.5 Global 6 km Distribution

We further used ERA5 pressure-level temperature, specific humidity, and geopotential fields {Hersbach, 2020} to extend the spaceborne sensitivity analysis from a one-dimensional standard atmosphere to realistic global mid-tropospheric conditions. A fixed geopotential height of 6 km was selected as a representative layer where pressure broadening is substantially weaker than near the surface while water vapor remains relevant for DIAL profiling. The ERA5 monthly fields were interpolated to 6 km and then averaged annually to diagnose how realistic pressure, temperature, and moisture variability modulate the Doppler-shift error outside the idealized standard-atmosphere profile.

The calculation uses the same representative spaceborne case as above (*v* = 7 km s<sup>-1</sup>, *θ* = 0.1 mrad, Δ*ν* = 1.70 MHz) and applies the Rayleigh–Doppler-broadened online cross section. [REF:fig-global-6km-error] shows the 2024 annual-mean pressure, temperature, H<sub>2</sub>O dry-air mixing ratio, and absolute H<sub>2</sub>O dry-air mixing-ratio error at 6 km. The interpolated pressure ranges from about 425 to 494 hPa and the corresponding relative retrieval error is nearly uniform, from 0.030 % to 0.033 %. Consequently, even though the relative error is small, the absolute mixing-ratio error mainly follows the 6 km moisture distribution, reaching up to 2.18 ppmv in humid tropical regions and remaining much smaller in dry subtropical and high-latitude regions. This global diagnostic complements the altitude-resolved profiles by showing where the mid-tropospheric Doppler bias has the largest absolute H<sub>2</sub>O impact under realistic annual-mean atmospheric conditions.

## 4 Discussion

### 4.1 Error Mechanism and Applicability

The altitude dependence identified above is mainly spectroscopic rather than kinematic. For a given platform geometry, Δ*ν* is fixed by the LOS velocity, but the response of Δ*σ* changes with pressure and temperature. Pressure broadening weakens from the surface to the upper troposphere, narrowing the local H<sub>2</sub>O absorption feature, while the HITRAN pressure-shift coefficient also moves the line center as pressure changes. When the online wavelength samples the wing of this narrowing and shifting feature, |d*σ*<sub>on</sub>/d*ν*| increases and a fixed Δ*ν* produces a larger fractional perturbation in Δ*σ*. Equation [EQREF:eq-relative-retrieval-error] then maps this spectroscopic perturbation into *ε*<sub>N</sub>(*z*).

The same mechanism should apply broadly to H<sub>2</sub>O DIAL lines, but the sign and magnitude of the Doppler-induced bias are not universal constants. They depend on the online placement relative to the local absorption feature, the local derivative d*σ*<sub>on</sub>/d*ν*, the pressure-induced shift of the line center, the line strength, and residual offline absorption. An online wavelength placed near a line peak may have a small local spectral slope under some atmospheric states, whereas placement on either wing can produce biases with opposite signs. Extending the analysis to other H<sub>2</sub>O bands should therefore recompute the local line shape and pressure-temperature dependence rather than scaling the present 823 nm result directly.

### 4.2 Implications for Airborne and Spaceborne DIAL

The airborne and spaceborne regimes differ not only in platform speed but also in the pointing geometry that is operationally plausible. Airborne speeds are much lower, but degree-scale effective LOS departures can occur under sustained attitude offsets, maneuvering, or instrument misalignment. In the spaceborne case, orbital velocity is much larger, but near-nadir operation keeps the relevant along-track pointing offsets in the sub-mrad range. The resulting spaceborne Δ*ν* values are comparable to the mild airborne cases but much smaller than the aggressive airborne configurations.

The practical implication is also different. Airborne Doppler errors may be correctable when aircraft attitude and beam geometry are measured accurately. For nadir-viewing spaceborne operation, however, an along-track pointing offset is more naturally treated as a persistent pointing-knowledge uncertainty unless the actual LOS geometry is available with sufficient accuracy for profile-by-profile correction. Thus, platform-motion Doppler shifts are unlikely to dominate the total error budget for the representative spaceborne cases evaluated here, but they should still be tracked as a systematic term because the upper-tropospheric sensitivity is stronger and the bias can be coherent over an entire profile. The practical importance of a given *ε*<sub>N</sub> also depends on the background H<sub>2</sub>O abundance: small relative errors can still yield ppmv-level absolute mixing-ratio biases in moist layers, whereas larger relative errors aloft may correspond to smaller absolute amounts in very dry air.

### 4.3 Limitations and Future Work

The present analysis is intentionally a direct Doppler-bias sensitivity study and has several deliberate simplifications. First, the receiver is represented by an effective RD-broadened molecular channel, with the *f*<sub>R</sub> sensitivity test used only as a simplified bracket on Rayleigh/Mie mixing. In practice, the return is a weighted sum of molecular and aerosol/cloud backscatter components whose ratio varies with altitude, and the cross sections experienced by those components depend on receiver spectral response. High Spectral Resolution Lidar (HSRL) observations provide one route for constraining aerosol and cloud backscatter partitioning in such coupled retrieval problems {Wang, 2022}.

Second, detector noise, atmospheric variability, and laser frequency noise are excluded from the main error budget, so the reported *ε*<sub>N</sub>(*z*) reflects only the systematic bias due to platform motion rather than the total retrieval uncertainty. Third, the Doppler-shift forward model assumes a constant LOS geometry over each profile; real platforms exhibit time-varying attitudes that should be statistically combined with the *ε*<sub>N</sub>(*z*) sensitivity to obtain a realistic error budget. Future work could therefore make the RD correction backscatter-ratio-aware, couple the Doppler module to a full signal simulator with random noise sources, and apply the same workflow to other H<sub>2</sub>O DIAL bands (e.g., 935 nm, 1.45 μm) and other DIAL species such as CO<sub>2</sub> and CH<sub>4</sub>.

---

## 5 CONCLUSION

We have established a simulation framework for quantifying platform-motion-induced Doppler bias in water-vapor DIAL profile retrievals. For the representative ~823 nm H<sub>2</sub>O configuration considered here, using HITRAN-based cross sections, a U.S. Standard Atmosphere profile, and a Rayleigh–Doppler-broadened receiver model, the airborne error remains below 0.25 % for moderate operating conditions (100–150 m s<sup>-1</sup> and 0.5°–1° effective LOS pointing/attitude departures). Across the broader airborne sweep, the maximum |*ε*<sub>N</sub>(*z*)| reaches 1.908 % only for the most aggressive case considered (250 m s<sup>-1</sup>, 5°). For the spaceborne cases (7 km s<sup>-1</sup>, 0.01–0.2 mrad along-track pointing offsets), |*ε*<sub>N</sub>(*z*)| remains below 0.176 % up to 16 km.

The dominant physical control is the frequency sensitivity of the online channel. The channel-separation diagnostic shows that the offline-only contribution accounts for only about 0.7–1.1 % of the full Doppler-shift response, because the offline wavelength lies in a weak and spectrally flat absorption region. The altitude dependence of |*ε*<sub>N</sub>| in both airborne and spaceborne cases follows from pressure broadening: as pressure decreases, the H<sub>2</sub>O line narrows, the local online spectral slope steepens, and a fixed Δ*ν* produces a larger fractional perturbation in the differential absorption cross section. The 2024 ERA5 6 km diagnostic further shows that, for the representative spaceborne case with *θ* = 0.1 mrad, the global annual-mean absolute H<sub>2</sub>O dry-air mixing-ratio error reaches up to 2.18 ppmv and is largest where mid-tropospheric moisture is abundant.

When the instantaneous LOS geometry is independently known, the same formulation can define a multiplicative correction factor under known geometry. Otherwise, especially for nadir-viewing spaceborne operation, platform-motion Doppler shifts are better treated as a pointing-uncertainty-driven systematic term. Although the present framework deliberately excludes detector noise, multiple scattering, and detailed Rayleigh/Mie partitioning, it provides a transparent baseline sensitivity benchmark for assessing Doppler-shift bias in current and future H<sub>2</sub>O DIAL designs and can be extended to other absorption bands or DIAL species.

---

## ACKNOWLEDGMENTS

**Acknowledgments:** The authors gratefully acknowledge the HITRAN team for providing the spectroscopic database used to calculate H<sub>2</sub>O absorption cross sections, and the Py4CAtS developers for the open-source line-by-line spectroscopy tools used in this study. ERA5 data were generated by the European Centre for Medium-Range Weather Forecasts (ECMWF) and accessed through the Copernicus Climate Data Store. The authors also thank the developers and maintainers of the open-source Python scientific-computing ecosystem used for numerical analysis and figure generation.

**Author contributions:** 
Conceptualization: CC, QL; 
Methodology: CC, XC, QL; 
Investigation: CC, JZ, JD, WX, WL; 
Data curation: CC, XZ, LL, WZ, SL, QC, CD, JL, XC; 
Resources: CC, DL, LW, CL, ZX, LZ, WC; 
Formal analysis: CC; 
Validation: CC; 
Visualization: CC, XC, LZ; 
Supervision: DL, QL; 
Project administration: DL; 
Funding acquisition: DL; 
Writing-original draft: CC; 
Writing-review & editing: CC, SC. 

**Funding:** This work was supported by the Major Special Project Engineering Center of the State Administration of Science; the Special Program of the National Natural Science Foundation of China (grant No.52441508); the Zhejiang University Global Partnership Fund; the China Meteorological Administration Climate Change Special Program (grant No.CMA-QBZ202302); the Excellent Young Scientist Program of Zhejiang Provincial Natural Science Foundation of China (grant No.LR19D050001); and the Fundamental Research Funds for the Central Universities (grant No.2021XZZX019).

**Competing interests:** The authors declare no competing interests.

---

## DATA AVAILABILITY

The simulation code is already publicly available at https://github.com/ChonghuiCheng64/h2o-dial-doppler-simulation.git. The repository contains the Python workflow for atmosphere-profile generation, HITRAN/Py4CAtS H2O cross-section LUT construction, Rayleigh-Doppler broadening, platform-motion Doppler-shift calculation, error propagation, diagnostic analysis, and figure generation. Large generated data products, including the full high-resolution cross-section LUT, ERA5 files, and intermediate numerical outputs, are not included in the GitHub repository because of file-size limitations, but can be regenerated using the scripts and instructions provided in the repository.


---

## FIGURE CAPTIONS

[CAPTION:fig-wide-spectrum:Figure] **Broad H<sub>2</sub>O absorption spectrum in the 700–1000 nm range.** H<sub>2</sub>O absorption cross section calculated with HITRAN/Py4CAtS for *p* = 1013.25 hPa and *T* = 300 K. Panel (a) shows the near-infrared 700–1000 nm spectral range. Panel (b) expands the selected online/offline wavelength region near 823 nm, with *λ*<sub>on</sub> and *λ*<sub>off</sub> marked by vertical lines. This broad standard-condition overview differs from [REF:fig-local-cross-section], which examines altitude-dependent line-shape changes around the selected online wavelength. *(file: figures/h2o_wide_absorption_700_1000nm.png)*

[CAPTION:fig-simulation-framework:Figure] **End-to-end simulation framework.** Inputs (blue) feed two parallel processing modules (orange): a Doppler-shift forward model (Equations [EQREF:eq-round-trip-doppler-shift]–[EQREF:eq-spaceborne-los-velocity]) and the H<sub>2</sub>O absorption cross-section LUT extraction. The two streams merge in a Doppler-shift correction and Rayleigh–Doppler broadening block (green dashed box; Equations [EQREF:eq-rd-effective-cross-section]–[EQREF:eq-doppler-shifted-differential-cross-section]), which feeds a differential-cross-section error-propagation model (purple; Equation [EQREF:eq-relative-retrieval-error]) that produces the altitude-resolved retrieval error *ε*<sub>N</sub>(*z*) and correction factor *C*(*z*) (gray output). *(file: figures/simulation_flowchart.png)*

[CAPTION:fig-doppler-geometry:Figure] **Doppler geometry schematic.** The platform velocity *v* is projected onto the laser line of sight to give *v*<sub>LOS</sub>, which produces the two-way frequency displacement Δ*ν* = 2*v*<sub>LOS</sub>*ν*<sub>0</sub>/*c*. This frequency shift displaces the laser relative to the H<sub>2</sub>O absorption cross section and perturbs the differential absorption cross section used in the DIAL retrieval. *(file: figures/Doppler geometry schematic.png)*

[CAPTION:fig-local-cross-section:Figure] **Local H<sub>2</sub>O absorption cross section near the selected online wavelength.** Left: full ±0.15 cm<sup>-1</sup> window at four altitudes, showing altitude-dependent line-shape evolution and pressure-induced line shifts near the online wavelength. Right: zoomed ±200 MHz window relevant to platform-motion Doppler shifts. Unlike the broad standard-condition spectrum in [REF:fig-wide-spectrum], this figure uses the pressure and temperature states of the altitude profile. *(file: figures/h2o_cross_section.png)*

[CAPTION:fig-pt-sensitivity:Figure] **Pressure-temperature dependence of online cross-section sensitivity.** H<sub>2</sub>O online absorption cross-section response to Doppler frequency shifts under different pressure and temperature conditions. Panels summarize representative pressure and temperature slices and pressure-temperature maps of local frequency sensitivity and absolute cross-section perturbation. *(file: figures/pt_cross_section_sensitivity.png)*

[CAPTION:fig-delta-sigma-response:Figure] **Differential-cross-section response to frequency offset.** Relative change of the differential absorption cross section, (Δ*σ*<sub>D</sub> − Δ*σ*<sub>0</sub>)/|Δ*σ*<sub>0</sub>|, as a function of frequency offset Δ*ν* at altitudes from 0 to 12 km. The slope at Δ*ν* = 0 measures the local frequency sensitivity of Δ*σ*. *(file: figures/delta_sigma_shift.png)*

[CAPTION:fig-airborne-error:Figure] **Airborne retrieval-error profiles.** Airborne relative water-vapor retrieval error *ε*<sub>N</sub>(*z*) for representative platform speeds *v* = 50, 100, 200, and 250 m s<sup>-1</sup> and LOS angles *α* = 0.5°, 1°, 2°, and 5°. *(file: figures/airborne_error_profile.png)*

[CAPTION:fig-spaceborne-error:Figure] **Spaceborne retrieval-error profiles and pointing-offset scaling.** Left: spaceborne relative water-vapor retrieval error *ε*<sub>N</sub>(*z*) for *v* = 7 km s<sup>-1</sup> and *θ* = 0.01, 0.05, 0.1, and 0.2 mrad over 0–16 km. Right: maximum |*ε*<sub>N</sub>| over 0–16 km as a function of *θ*, with the top axis showing the corresponding Δ*ν*. *(file: figures/spaceborne_error_profile.png)*

[CAPTION:fig-rayleigh-fraction:Figure] **Sensitivity to Rayleigh spectral fraction.** Sensitivity of the maximum Doppler-induced water-vapor retrieval error to the assumed Rayleigh spectral fraction *f*<sub>R</sub>. The effective online absorption cross section is modeled as *σ*<sub>on,eff</sub> = *f*<sub>R</sub>*σ*<sub>on,RD</sub> + (1 − *f*<sub>R</sub>)*σ*<sub>on,narrow</sub>, with *f*<sub>R</sub> = 0.25, 0.50, 0.75, and 1.00. Airborne maxima are evaluated over 0–12 km, and spaceborne maxima over 0–16 km. *(file: figures/rayleigh_fraction_sensitivity.png)*

[CAPTION:fig-global-6km-error:Figure] **Global 2024 annual-mean 6 km atmospheric state and Doppler-induced H<sub>2</sub>O mixing-ratio error.** 2024 annual-mean (a) pressure, (b) temperature, (c) H<sub>2</sub>O dry-air mixing ratio, and (d) absolute H<sub>2</sub>O dry-air mixing-ratio error at 6 km for the representative spaceborne case *v* = 7 km s<sup>-1</sup>, *θ* = 0.1 mrad, and Δ*ν* = 1.70 MHz. The calculation uses ERA5 pressure-level fields interpolated to 6 km and Rayleigh–Doppler-broadened online cross sections. *(file: figures/global_6km_doppler_error_annual_rd.png)*

## REFERENCES

[1] Held IM, Soden BJ. Water vapor feedback and global warming. Annu Rev Energy Environ. 2000;25:441–475.

[2] Sherwood SC, Roca R, Weckwerth TM, Andronova NG. Tropospheric water vapor, convection, and climate. Rev Geophys. 2010;48:RG2001.

[3] Wulfmeyer V, Bösenberg J. Ground-based differential absorption lidar for water-vapor profiling: assessment of accuracy, resolution, and meteorological applications. Appl Opt. 1998;37(18):3825–3844.

[4] Bösenberg J. Ground-based differential absorption lidar for water-vapor and temperature profiling: methodology. Appl Opt. 1998;37(18):3845–3860.

[5] Spuler SM, Repasky KS, Morley B, Moen D, Hayman M, Nehrir AR. Field-deployable diode-laser-based differential absorption lidar (DIAL) for profiling water vapor. Atmos Meas Tech. 2015;8(3):1073–1087.

[6] Späth F, Behrendt A, Muppa SK, Metzendorf S, Riede A, Wulfmeyer V. 3-D water vapor field in the atmospheric boundary layer observed with scanning differential absorption lidar. Atmos Meas Tech. 2016;9(4):1701–1720.

[7] Ehret G, Kiemle C, Renger W, Simmet G. Airborne remote sensing of tropospheric water vapor with a near-infrared differential absorption lidar system. Appl Opt. 1993;32(24):4534–4551. doi:10.1364/AO.32.004534.

[8] Browell EV, Ismail S, Grant WB. Differential absorption lidar (DIAL) measurements from air and space. Appl Phys B. 1998;67:399–410.

[9] Bruneau D, Quaglia P, Flamant C, Pelon J. Airborne lidar LEANDRE II for water-vapor profiling in the troposphere. II. First results. Appl Opt. 2001;40(21):3462–3475.

[10] Wirth M, Fix A, Mahnke P, Schwarzer H, Schrandt F, Ehret G. The airborne multi-wavelength water vapor differential absorption lidar WALES: system design and performance. Appl Phys B. 2009;96:201–213.

[11] Behrendt A, Wulfmeyer V, Schaberl T, Bauer HS, Kiemle C, Ehret G, et al. Intercomparison of water vapor data measured with lidar during IHOP_2002. Part II: Airborne-to-airborne systems. J Atmos Ocean Technol. 2007;24(1):22–39.

[12] Carroll BJ, Nehrir AR, Kooi SA, Collins JE, Barton-Grimley RA, Notari A, et al. Differential absorption lidar measurements of water vapor by the High Altitude Lidar Observatory (HALO): retrieval framework and first results. Atmos Meas Tech. 2022;15:605–626. doi:10.5194/amt-15-605-2022.

[13] Di Girolamo P, Behrendt A, Kiemle C, Wulfmeyer V, Bauer H, Summa D, et al. Simulation of satellite water vapour lidar measurements: performance assessment under real atmospheric conditions. Remote Sens Environ. 2008;112(4):1552–1568. doi:10.1016/j.rse.2007.08.008.

[14] Nehrir AR, Kiemle C, Lebsock MD, Kirchengast G, Buehler SA, Löhnert U, et al. Emerging technologies and synergies for airborne and space-based measurements of water vapor profiles. Surv Geophys. 2017;38:1445–1482. doi:10.1007/s10712-017-9448-9.

[15] Di Girolamo P, Behrendt A, Wulfmeyer V. Spaceborne profiling of atmospheric thermodynamic variables with Raman lidar: performance simulations. Opt Express. 2018;26(7):8125–8161.

[16] Barton-Grimley RA, Nehrir AR. Sensitivity analysis of space-based water vapor differential absorption lidar at 823 nm. Front Remote Sens. 2024;5:1404877. doi:10.3389/frsen.2024.1404877.

[17] Schotland RM. Errors in the lidar measurement of atmospheric gases by differential absorption. J Appl Meteorol. 1974;13(1):71–77.

[18] Späth F, Metzendorf S, Behrendt A, Wizemann HD, Wagner G, Wulfmeyer V. Online/offline injection seeding system with high frequency-stability and low crosstalk for water vapor DIAL. Opt Commun. 2013;309:37–43. doi:10.1016/j.optcom.2013.07.003.

[19] Gordon IE, Rothman LS, Hargreaves RJ, Hashemi R, Karlovets EV, Skinner FM, et al. The HITRAN2020 molecular spectroscopic database. J Quant Spectrosc Radiat Transf. 2022;277:107949.

[20] Schreier F, Gimeno García S, Hochstaffl P, Städt S. Py4CAtS—PYthon for Computational ATmospheric Spectroscopy. Atmosphere. 2019;10(5):262. doi:10.3390/atmos10050262.

[21] Ansmann A. Errors in ground-based water-vapor DIAL measurements due to Doppler-broadened Rayleigh backscattering. Appl Opt. 1985;24(21):3476–3480. doi:10.1364/AO.24.003476.

[22] Ansmann A, Bösenberg J. Correction scheme for spectral broadening by Rayleigh scattering in differential absorption lidar measurements of water vapor in the atmosphere. Appl Opt. 1987;26(15):3026–3032.

[23] Ismail S, Browell EV. Airborne and spaceborne lidar measurements of water vapor profiles: a sensitivity analysis. Appl Opt. 1989;28(17):3603–3615.

[24] Cao X, Zhang L, Zhang X, Yang S, Deng Z, Zhang X, Jiang Y. Study on the impact of the Doppler shift for CO₂ lidar remote sensing. Remote Sens. 2022;14(18):4620.

[25] Cheng C, Liu D, Wang S, Zhang X, Zhang L, Chen W, Liu J, Wan X, Chen W, Chen X, Zhang J, Deng J, Xu W, Wu L, Liu C, Xiang Z. Estimating strong point CO₂ emissions by combining spaceborne IPDA lidar and HSRL. Remote Sens Environ. 2025;328:114898.

[26] Wang S, Cheng C, Chen S, Liu J, Zhang X, Bu L, Zhang J, Zhang K, Deng J, Xu W, Chen W, Liu D. Development of China's Atmospheric Environment Monitoring Satellite CO₂ IPDA lidar retrieval algorithm based on airborne campaigns. Remote Sens Environ. 2024;315:114473.

[27] Gurvich AS, Kulikov VA. Impact of pitch angle fluctuations on airborne lidar forward sensing along the flight direction. Atmos Meas Tech. 2017;10:3851–3864. doi:10.5194/amt-10-3851-2017.

[28] Amediek A, Fix A, Wirth M, Ehret G. Pointing verification method for spaceborne lidars. Remote Sens. 2017;9(1):56. doi:10.3390/rs9010056.

[29] Hersbach H, Bell B, Berrisford P, Hirahara S, Horányi A, Muñoz-Sabater J, et al. The ERA5 global reanalysis. Q J R Meteorol Soc. 2020;146(730):1999–2049. doi:10.1002/qj.3803.

[30] Wang N, Zhang K, Shen X, Wang Y, Li J, Li C, Mao J, Malinka A, Zhao C, Russell L, Guo J, Gross S, Liu C, Yang J, Chen F, Wu L, Chen S, Ke J, Xiao D, Zhou Y, Fang J, Liu D. Dual-field-of-view high-spectral-resolution lidar: Simultaneous profiling of aerosol and water cloud to study aerosol–cloud interaction. Proc Natl Acad Sci U S A. 2022;119(10):e2110756119.

[31] National Academies of Sciences, Engineering, and Medicine. Thriving on Our Changing Planet: A Decadal Strategy for Earth Observation from Space. Washington (DC): National Academies Press; 2018. doi:10.17226/24938.

[32] Teixeira J, Piepmeier JR, Nehrir AR, Ao CO, Chen SS, Clayson CA, et al. Toward a Global Planetary Boundary Layer Observing System: The NASA PBL Incubation Study Team Report. NASA PBL Incubation Study Team; 2021.

[33] Späth F, Behrendt A, Wulfmeyer V. Minimization of the Rayleigh-Doppler error of differential absorption lidar by frequency tuning: a simulation study. Opt Express. 2020;28(20):30324–30339. doi:10.1364/OE.396568.
