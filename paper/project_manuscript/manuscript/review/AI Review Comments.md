# AI Review Comments List

Target journal perspective: *Journal of Quantitative Spectroscopy and Radiative Transfer* (JQSRT) editor and domain reviewers.

This checklist records review-style suggestions for the manuscript:

`<active_manuscript_path>`

---

## Overall Editorial Assessment

- [ ] Clarify the manuscript's JQSRT fit more explicitly.
  - Current fit: atmospheric spectroscopy, HITRAN-based absorption cross sections, line-shape sensitivity, Rayleigh-Doppler broadening, and remote-sensing error propagation.
  - Risk: the paper may read as a DIAL engineering simulation unless the spectroscopy/radiative-transfer mechanism is emphasized more strongly.

- [ ] Strengthen the novelty statement.
  - Make clear what is new relative to classical DIAL error theory, Rayleigh-Doppler correction work, IPDA/CO2 Doppler studies, and recent 823 nm H2O DIAL sensitivity studies.
  - Suggested contributions to state explicitly:
    - height-resolved H2O DIAL platform-motion Doppler-bias mapping;
    - online/offline channel-separation diagnostic;
    - Rayleigh-Doppler-broadened effective cross-section LUT framework;
    - quantitative airborne/spaceborne bias ranges for a representative 823 nm design.

---

## Major Issues

### 1. Doppler Frequency-Frame Justification

- [ ] Add a stricter derivation or explanation for the use of the two-way Doppler shift in Equation (3).
  - Potential reviewer concern: DIAL absorption occurs along the outgoing and return paths, while platform motion and backscattered return spectra involve different reference frames.
  - Clarify whether the cross section is evaluated in the atmospheric rest frame, platform/laser frame, or receiver frame.
  - Explain why the model uses:

    $$
    \Delta \nu = \frac{2v_{\mathrm{LOS}}}{c}\nu_0
    $$

    for the effective frequency displacement.
  - Consider adding this as a short Methods paragraph or Supplementary Derivation S2.

- [ ] Define the sign convention for positive Δν more rigorously.
  - Current text explains that reversing LOS velocity reverses the bias sign.
  - Add a compact statement linking positive Δν to the chosen online line wing and the sign of ε_N.

### 2. Rayleigh/Mie Partitioning

- [x] Consider adding a simple sensitivity test for Rayleigh/Mie mixing.
  - Current limitation: receiver is represented by an effective RD-broadened molecular channel.
  - Reviewer risk: for JQSRT, the scattering-weighted spectral response may be considered central rather than optional.
  - Suggested supplementary test:
    - define an effective online cross section as a weighted mixture of RD-broadened molecular and narrow Mie/aerosol contributions;
    - evaluate Rayleigh fraction values such as 0, 0.5, and 1;
    - report how max |ε_N| changes for representative airborne and spaceborne cases.

- [x] If no new calculation is added, strengthen the limitation statement.
  - Explain when the current molecular-channel approximation is expected to be valid.
  - Clarify how aerosol/cloud layers could alter the magnitude of the RD correction.

### 3. Spectral-Line Specification

- [x] Provide exact online/offline spectral parameters for the 823 nm case.
  - Include exact wavelength or wavenumber for online and offline channels.
  - Identify the dominant HITRAN H2O transition near the online wavelength, if feasible.
  - Add relevant spectroscopic parameters:
    - line intensity;
    - air-broadened half-width;
    - temperature exponent;
    - pressure-induced line-shift coefficient;
    - lower-state energy.

- [x] Explain why this wavelength pair is representative.
  - Link the choice to the cited space-based 823 nm H2O DIAL sensitivity study.
  - Clarify whether conclusions are expected to transfer qualitatively to other H2O DIAL lines.

### 4. Role of Figure 2 Software Interface

- [x] Reassess whether the software GUI screenshot should remain in the main manuscript.
  - JQSRT reviewers may see a GUI screenshot as less central than the spectroscopic/RT analysis.
  - Options:
    - move Fig. 2 to Supplementary Material;
    - replace it with a Doppler geometry schematic;
    - replace it with a frequency-frame schematic showing online/offline positions, platform shift, and RD convolution.

- [x] If Fig. 2 remains in the main text, justify it as part of the reproducible simulation workflow.
  - Avoid overemphasizing a single GUI parameter set.
  - Keep quantitative claims tied to the scripted pipeline.

### 5. Global Near-Surface Distribution

- [x] Tighten the rationale for the global near-surface analysis.
  - Current rationale includes human relevance, which may sound more application-motivated than JQSRT-motivated.
  - Reframe the section as projecting the pressure-temperature sensitivity surface onto realistic global atmospheric states.

- [x] Make clear that Figure 8 tests P-T variability rather than seasonal or humidity variability.
  - The error is driven by pressure-temperature effects on the cross section, not by water-vapor abundance directly.

- [x] Consider whether Figure 8 should remain in the main text.
  - Keep it if it supports generalization from the standard atmosphere to realistic P-T fields.
  - Move to Supplementary if the manuscript becomes too application-heavy.

---

## Moderate Issues

### 6. Abstract and Introduction

- [x] Revise the Abstract to emphasize the spectroscopic mechanism.
  - Add that reduced pressure broadening at altitude steepens the local online spectral slope, causing larger fractional cross-section perturbations for the same MHz-scale Doppler shift.

- [x] Make the novelty gap sharper in the Introduction.
  - Avoid only saying that a framework is "relatively lacking."
  - State specifically that existing studies do not map platform-motion-induced Doppler shifts into altitude-resolved H2O DIAL retrieval bias with RD-broadened effective cross sections.

- [x] Check whether the phrase "prospective spaceborne platforms" is sufficiently supported by citations.
  - Ensure references used as spaceborne context are genuinely spaceborne or spaceborne-design studies.

### 7. Methods Clarity

- [ ] Add the exact interpolation and convolution implementation details needed for reproducibility.
  - Confirm pressure/temperature interpolation method.
  - Confirm wavenumber/frequency interpolation method.
  - State whether extrapolation is ever required.

- [ ] Clarify the relationship between the high-resolution LUT and the ±200 MHz extracted axis.
  - The LUT has ~0.390 MHz spectral spacing, while the extracted offset axis is sampled at 1 MHz.
  - Explain why 1 MHz sampling is sufficient for the considered Doppler shifts.

- [ ] Check terminology: frequency, wavenumber, wavelength.
  - Ensure Δν always denotes frequency shift, not wavenumber shift.
  - Use wavenumber only when discussing HITRAN/LUT spectral grids.

### 8. Results Interpretation

- [ ] Strengthen the interpretation of Figure 5.
  - Explicitly connect ε_{Δσ}(Δν) to ε_N(z):

    $$
    \varepsilon_N \approx -\varepsilon_{\Delta\sigma}
    $$

    for small perturbations.

- [ ] Verify that all stated maxima match `error_profiles.npz`.
  - Airborne maximum: 1.872%.
  - Spaceborne θ = 0.2 mrad: 0.176%.
  - Representative spaceborne θ = 0.1 mrad: 0.088%.

- [ ] Keep the sign explanation consistent.
  - Positive Δν in the current line placement gives Δσ_D > Δσ_0 and therefore ε_N < 0.

### 9. Discussion

- [x] Reduce repetition of Results in the Discussion.
  - Focus on mechanism, generality, and implications.

- [x] Add a short paragraph on generality to other H2O lines.
  - Emphasize that magnitude and sign depend on online placement, local derivative, pressure shift, and line strength.

- [x] Strengthen the "single-frequency approximation is conservative" claim.
  - If possible, quantify with one representative comparison.
  - If not, soften the wording to avoid overgeneralization.

---

## Presentation and Figure Issues

### 10. Figure Set

- [ ] Improve Figure 7 label placement manually or simplify labels.
  - Current right-panel point labels may require manual tuning.
  - Consider removing point labels and letting Table 3 carry exact values.

- [ ] Ensure all figures use consistent fonts, line widths, panel spacing, and caption style.
  - Particularly check Figures 4, 6, 7, and 8.

- [ ] Check whether captions are self-contained.
  - Each caption should define ε_N, Δν, θ, and α when needed.
  - Avoid relying on main text for critical plotting definitions.

### 11. Formatting and Journal Style

- [ ] Convert the manuscript from Markdown to the intended submission format.
  - JQSRT will require standard manuscript formatting, likely Word or LaTeX through Elsevier guidelines.

- [ ] Confirm all Greek symbols and superscripts render correctly after conversion.
  - Pay special attention to ε_N, Δσ, Δν, α, θ, σ_on, σ_off.

- [ ] Use consistent unit formatting.
  - Examples: m s^-1, km s^-1, cm^-1, MHz, mrad.
  - Decide whether to use Unicode superscripts or journal-style text.

- [ ] Remove placeholders before submission.
  - Affiliations.
  - Corresponding author.
  - Acknowledgments.
  - Funding.
  - Author contributions.

---

## References

- [x] Expand and refine references.
  - Add more literature on:
    - DIAL frequency stability and wavelength-locking errors;
    - HITRAN/Py4CAtS or line-by-line cross-section computation;
    - Rayleigh-Doppler or Rayleigh-Brillouin spectral broadening;
    - airborne/spaceborne water-vapor DIAL design and mission concepts;
    - Doppler effects in lidar remote sensing.

- [x] Verify that each reference supports the sentence where it is cited.
  - For example, avoid using an airborne LEANDRE II citation as direct support for spaceborne background.

- [x] Prefer JQSRT or spectroscopy/RT references where possible.
  - This helps align the manuscript with the target journal's readership.

---

## Data and Reproducibility

- [x] Prepare a public or private-for-review repository before submission.
  - Include scripts, figure-generation workflow, numerical outputs, and environment file.

- [x] Decide how to distribute the large HITRAN/Py4CAtS LUT.
  - Options:
    - deposit full LUT in Zenodo;
    - provide a reduced reproducibility subset;
    - provide scripts and instructions to regenerate the LUT.

- [x] Add a clear data availability statement.
  - Replace "will be deposited upon publication" with repository DOI/accession information before submission.

- [x] Add a reproducibility table or README.
  - List:
    - script order;
    - input files;
    - generated outputs;
    - figure filenames;
    - expected key numerical values.

---

## Likely Review Outcome

- [ ] Treat the current manuscript as likely "Major Revision" quality for JQSRT.
  - Strengths:
    - clear physical problem;
    - quantitative framework;
    - HITRAN/RD-based cross-section treatment;
    - useful airborne and spaceborne error bounds.
  - Main risks:
    - Doppler reference-frame justification;
    - simplified Rayleigh/Mie treatment;
    - novelty positioning;
    - GUI/application-heavy presentation;
    - limited spectroscopic line-parameter reporting.
