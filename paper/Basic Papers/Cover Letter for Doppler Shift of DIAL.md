Dear Editor,

We are pleased to submit our manuscript, *"Simulation Study on the Impact of Platform-Motion-Induced Doppler Shift on Water Vapor DIAL Profiling,"* for consideration as a research article in the *Journal of Geophysical Research: Atmospheres*.

Differential absorption lidar (DIAL) is one of the few active remote-sensing techniques on a credible path toward high-accuracy, high-spatial-resolution water-vapor profiling, which is important for understanding the hydrological cycle, the thermodynamic structure of the lower troposphere, and broader atmospheric circulation. Recent 823 nm spaceborne H<sub>2</sub>O DIAL studies set <2 % as a baseline systematic-error target. Closing that budget requires every term that perturbs the effective frequency relative to the absorption line — laser center-frequency uncertainty, linewidth, spectral purity, and Rayleigh–Doppler broadening — to be individually quantified; the community has already characterized each of these. Platform-motion-induced Doppler shift is another such term, and — to the best of our knowledge — has not yet been quantified for H<sub>2</sub>O DIAL profiling in an altitude-resolved way.

In this work, we develop a forward-model simulation framework that couples platform-motion Doppler shifts to a representative ~823 nm H<sub>2</sub>O DIAL configuration through a HITRAN/Py4CAtS line-by-line cross-section look-up table and a Rayleigh–Doppler effective-cross-section treatment. The framework delivers three findings of direct interest to JGR: Atmospheres readers:

1. **First altitude-resolved quantification** of the platform-motion Doppler-shift bias on H<sub>2</sub>O DIAL retrievals, expressed as a relative error *ε*<sub>N</sub>(*z*) propagated through the differential absorption cross section.
2. **Doppler-shift bias magnitudes for realistic configurations**: |*ε*<sub>N</sub>| remains below 0.20 % up to 12 km for typical airborne operating conditions (1°, 120 m s<sup>-1</sup>), reaches 1.91 % for an aggressive 250 m s<sup>-1</sup> / 5° case, and stays below 0.18 % up to 16 km for spaceborne configurations (7 km s<sup>-1</sup>, 0.01–0.2 mrad), making the term smaller than dominant DIAL error sources but still non-negligible in a tight <2 % systematic-error budget.
3. **A physical mechanism**: the altitude growth of the bias is driven by pressure-induced H<sub>2</sub>O line narrowing, which steepens the online spectral slope and amplifies the response to the same MHz-scale Doppler shift.

These results directly inform error budgets and pointing-accuracy requirements for upcoming airborne and spaceborne H<sub>2</sub>O DIAL missions, and the framework is general — it is readily extensible to other H<sub>2</sub>O absorption bands and other DIAL species. The simulation code is publicly available at https://github.com/ChonghuiCheng64/h2o-dial-doppler-simulation.git, allowing reviewers and readers to reproduce every reported result.

This manuscript reports original work that has not been published previously and is not under consideration by any other journal. All co-authors have read and approved this submission. The authors declare no competing interests.

If you feel that the manuscript is appropriate for your journal, we would like to provide a list of possible reviewers with expertise on the topic for your consideration:
1. **Dr. Florian Späth** — Institute of Physics and Meteorology, University of Hohenheim, Germany. Lead author of multiple H<sub>2</sub>O DIAL spectroscopy and instrument-systematics studies cited in this work (Späth 2013, 2016, 2020); recognized expert on H<sub>2</sub>O DIAL absorption-line modeling. *Email: f.spaeth@uni-hohenheim.de*
2. **Dr. Amin R. Nehrir** — NASA Langley Research Center, Hampton, VA, USA. Principal investigator on the HALO airborne H<sub>2</sub>O DIAL and a leading proponent of spaceborne H<sub>2</sub>O DIAL missions (Nehrir 2017); ideal reviewer for the airborne/spaceborne error-budget framing of this paper. *Email: amin.r.nehrir@nasa.gov*
3. **Dr. Paolo Di Girolamo** — School of Engineering, University of Basilicata, Potenza, Italy. Lead of the WALES spaceborne H<sub>2</sub>O DIAL mission-concept work and associated error-budget analyses (Di Girolamo 2008, 2018). *Email: digirolamo@unibas.it*
4. **Dr. Tomoaki Nishizawa** — Center for Environmental Measurement and Analysis, National Institute for Environmental Studies (NIES), Tsukuba, Japan. Active in atmospheric-lidar network operations and retrieval-systematics analysis across the Asia-Pacific. *Email: nisizawa@nies.go.jp*
5. **Prof. Songhua Wu** — Department of Marine Technology, Ocean Remote Sensing Institute, Ocean University of China, Qingdao, China. Active in coherent-Doppler and atmospheric-profiling lidar; provides an independent Asia-Pacific perspective on Doppler-related lidar systematics. *Email: wush@ouc.edu.cn*

Sincerely,

**Dong Liu** (on behalf of all authors)
Corresponding author
State Key Laboratory of Extreme Photonics and Instrumentation, College of Optical Science and Engineering, Zhejiang University, Hangzhou 310027, China
Email: liudongopt@zju.edu.cn

---

## Key Points (for the JGR: Atmospheres submission form)

1. First altitude-resolved quantification of platform-motion Doppler-shift bias on water vapor DIAL using a forward-model simulation framework.
2. Doppler-shift bias ranges from <0.2 % to 1.91 % across simulated scenarios and should be accounted for in tight <2 % H<sub>2</sub>O DIAL systematic-error budgets.
3. Doppler-shift bias grows with altitude as pressure narrowing steepens the H<sub>2</sub>O online slope, amplifying response to MHz-scale Doppler shifts.
