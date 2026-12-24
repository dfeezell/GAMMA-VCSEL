/* Help & Theory text for the "Help & Theory" tab. */
window.ABOUT_HTML = `
<p class="note"><b>Version 3.135</b> (December 2026). This tab is a short summary. The full <a href="docs/GAMMA-VCSEL_Manual.pdf" target="_blank" rel="noopener">user manual (PDF)</a> covers operation, the physics, assumptions and limitations in detail.</p>
<h2>Getting started</h2>
<p>The quickest start is <b>File ▸ Templates</b>, grouped by material system (GaAs, InP, GaN). Each template follows a published device, and its <b>Design Notes</b> tab gives
the source paper, the published layer values, and every choice made where the paper is silent (for example spacer thicknesses solved to put the wells on a standing-wave peak).
Load the template closest to your device and edit it. The notes are saved with the design and can be edited.</p>
<p>The design is a list of layers from the <b>exit medium</b> (top, usually air) down to the <b>substrate</b>; both are semi-infinite.
Use <b>＋ Layer</b> / <b>＋ Group</b> to build the stack. A <b>group</b> is a block of layers repeated <i>N</i> times. DBRs and
multi-quantum-well active regions are groups, so changing the number of mirror pairs or wells only means editing the “×” box.
Give the mirror groups the role <i>Top DBR</i> / <i>Bottom DBR</i>, and set <i>Layer type = active</i> on the gain layers (the wells).</p>
<p>Thickness can be entered in <b>nm</b> or in <b>waves</b>, meaning optical thickness <span class="eq">n(λ<sub>design</sub>) · d / λ<sub>design</sub></span>
so a quarter-wave layer is 0.25. Changing the design wavelength rescales every layer given in waves; layers given in nm stay fixed, as in Vertical.</p>
<p>Every edit re-runs the analysis automatically. <b>↶ Undo</b> / <b>↷ Redo</b> in the toolbar (Ctrl+Z / Ctrl+Y outside text boxes) step back and forward through changes to the design. The design is kept in your browser between visits. Use <b>File → Save</b> to keep a copy and share it.
<b>File → Open</b> also reads old Vertical <code>.vrt</code> files.</p>

<h2>Method</h2>
<h3>Transfer matrices</h3>
<p>The field in each layer is <span class="eq">E(z) = A e<sup>ikz</sup> + B e<sup>−ikz</sup>,   k = 2π ñ / λ,   ñ = n + iκ</span>
with time dependence e<sup>−iωt</sup>, so κ &gt; 0 is loss. An absorption coefficient α (cm⁻¹) enters as κ = αλ/4π, and gain is α &lt; 0.
E and H are matched at every interface using 2×2 characteristic matrices. All integrals of |E|² over a layer are done analytically, with no sampling error.</p>
<h3>Threshold</h3>
<p>The same material gain g is applied to every active layer. The program solves for the wavelength λ and gain g at which the structure
supports a field with <i>only outgoing waves</i> in the exit medium and the substrate. This is the condition for infinite transmission (Vertical's threshold condition).
It uses a complex-wavelength (quasi-normal mode) solve of the passive cavity to start, then a 2D Newton iteration on (λ, g).</p>
<h3>Gain and loss budget</h3>
<p>At threshold, the power generated in the active layers equals the power absorbed in the passive layers plus the power leaving through the top and bottom.
Locally, the absorbed power density is <span class="eq">p(z) = α n |E(z)|²</span> and the power flux of a wave is n|A|².
Every term is divided by the one-way power flux in the active layers, P<sub>ref</sub> = n<sub>a</sub>(|A|²+|B|²)/2, to give the “round-trip” fractions:</p>
<span class="eq">RT gain = 2 g<sub>th</sub> L<sub>a</sub> Γ<sub>enh</sub> = RT internal loss + RT transmission (top + bottom)</span>
<p>Here Γ<sub>enh</sub> = ⟨|E|²⟩<sub>active</sub> / (|A|²+|B|²) is the gain enhancement factor. It is the standing-wave overlap with the wells relative to the local
mean, and is 2 for a thin well at an antinode. The longitudinal confinement factor is the share of the stored energy in the active layers, by default with the dispersive energy density (the one the photon lifetime uses),
<span class="eq">Γ = ∫<sub>active</sub> n n<sub>g</sub>|E|² dz / ∫<sub>stack</sub> n n<sub>g</sub>|E|² dz</span>
(the Γ weighting option on the Results tab switches to the non-dispersive n²|E|² form; g<sub>th</sub>, λ and the efficiencies do not change).
This defines the energy length L<sub>E</sub> = Γ<sub>enh</sub> L<sub>a</sub>/Γ, the length that makes Γ = Γ<sub>enh</sub>L<sub>a</sub>/L exact. It is not the Coldren effective cavity length L<sub>cav</sub> + L<sub>pen,1</sub> + L<sub>pen,2</sub> (shown separately); it changes, for example, when the active region grows into regions of different index. The per-length losses use L = L<sub>E</sub>:
<span class="eq">α<sub>i</sub> = −ln(1 − RT loss) / 2L,   α<sub>m</sub> = (1/2L) ln[1/((1 − T<sub>up</sub>)(1 − T<sub>down</sub>))]   (exact, default)<br>α<sub>i</sub> = RT loss / 2L,   α<sub>m</sub> = RT transmission / 2L,   Γ g<sub>th</sub> = α<sub>i</sub> + α<sub>m</sub>   (linear, as Vertical)</span>
The linear forms are the definitions in the course notes (“Vertical Gain and Loss Definitions”), with R<sub>up/down</sub> = exp(−RT transmission up/down); the exact forms use R<sub>up/down</sub> = 1 − RT transmission up/down. The photon lifetime is the stored energy, (ε<sub>0</sub>/2)∫ n n<sub>g</sub> |E|² dz with the group index n<sub>g</sub> of each layer, divided by the power lost to absorption and output. In both cases
the external differential efficiency is η<sub>d</sub> = η<sub>i</sub> × RT transmission / RT gain (slope efficiency η<sub>d</sub> hν/q in W/A).</p>
<h3>Cavity length, penetration depth and confinement (course notes)</h3>
<p>The main Results table reports the physical length and the optical thickness Σ n d / λ<sub>las</sub> of the cavity (all layers between the Top DBR and
Bottom DBR groups; 1.0 is a one-wavelength cavity). A collapsed section at the end of the table, <i>Hand-calculation cross-check</i>, also follows the ECE 577 notes (“Vertical Gain and Loss Definitions”) and Coldren &amp; Corzine Appendix 7.
Coldren &amp; Corzine give the penetration depth of a quarter-wave mirror in closed form</p>
<span class="eq">m<sub>eff</sub> = tanh[m ln(n<sub>2</sub>/n<sub>1</sub>)] / tanh[ln(n<sub>2</sub>/n<sub>1</sub>)],   L<sub>eff</sub> = ½ m<sub>eff</sub> Λ [1/(1+r²) − 1/(2m<sub>eff</sub>)]</span>
<p>measured from the first low-index layer. A7.25 is exact, but it measures the phase delay of a wave traveling at the mirror's average index
n̄ = λ/2Λ. Measured in the cavity medium next to the mirror instead, the same delay corresponds to a length shorter by n̄/n<sub>cav</sub>
(about 9% for AlAs/GaAs mirrors next to GaAs). The main Results table (Mirrors section) lists the depths computed from the actual
reflection phase, ½|dφ/dβ| with β = 2πn<sub>cav</sub>/λ, which also cover mirrors that are not ideal quarter-wave stacks or that start with a
low-index layer next to a lower-index cavity. The exact, energy-weighted Γ in the Confinement section needs no penetration depth at all.
A high-index mirror layer that touches the cavity is counted in the cavity. The effective length is then
<span class="eq">L = L<sub>cav</sub> + L<sub>eff,1</sub> + L<sub>eff,2</sub>,   Γ = Γ<sub>enh</sub> L<sub>a</sub> / L</span>
from which the modal gain, ⟨α<sub>i</sub>⟩, α<sub>m</sub>, R<sub>up</sub>, R<sub>down</sub> and the effective optical length χ = L n<sub>eff</sub>/λ<sub>0</sub> (cavity plus penetration depths) follow.
The Ch. 3 approximations (tanh(2mr)/2κ, Λ/4r, λ/4Δn) are shown in the mirror table for comparison.
This Γ is not the same quantity as the energy-weighted Γ in the main table. The two can differ by 10–20%, because the penetration-depth model replaces each mirror by a hard wall at L<sub>eff</sub>. Use it to check hand calculations; use the main table for design.</p>
<h3>Linear or exact round-trip conversion</h3>
<p>The transfer-matrix solve gives the threshold gain and the round-trip fractions exactly. Turning those fractions into losses per length
and mirror reflectances can be done two ways, chosen on the Results tab:</p>
<ul><li><b>Linear (as Vertical):</b> α = RT/2L, R = exp(−trans.), Γg<sub>th</sub> = ⟨α<sub>i</sub>⟩ + α<sub>m</sub> exactly. This matches Vertical and the course notes.</li>
<li><b>Exact:</b> RT = 1 − e<sup>−2αL</sup>, so α = −ln(1 − RT)/2L, and R = 1 − trans. Differences are of order RT/2, typically 0.1–0.5% for a VCSEL.</li></ul>
<p>The field sampling on the Field tab only sets how finely |E|² is plotted. Every integral (gain, loss, Γ<sub>enh</sub>, confinement) is done analytically,
and the peak |E|² is refined inside its layer, so the results do not depend on the sampling. The Vertical column always uses Vertical's 0.1 nm rule.</p>
<h3>DBR Design tab</h3>
<p>Designs a DBR mirror on its own, for a VCSEL or as a stand-alone coating: a single quarter-wave stack or a graded multi-section mirror. First choose the <b>Mirror</b> viewpoint: <i>Bottom DBR</i> (from the cavity, looking down), <i>Top DBR</i> (from the cavity, looking up),
or a stand-alone mirror lit from above or from below. For the two DBR choices the incident medium is the cavity layer next to the mirror and the 1st layer is the one touching the cavity;
the drawing shows the mirror as it will sit in the stack (a top DBR has the cavity side at the bottom), and Insert keeps the 1st layer next to the cavity.
Then choose the two layers and the exit medium, and set the number of pairs.
The tab starts from the loaded design's own mirror (graded and multi-section mirrors included); a line above the results says where the values came from.
<b>＋ Add section</b> adds a further section with its own layers, pairs, λ<sub>0</sub> and (optionally) grading, e.g. a second stack at a longer λ<sub>0</sub> to widen the stopband; Insert replaces all sections of that mirror.
The tab shows the spectrum, R at λ<sub>0</sub> (transfer matrix and analytic), the stopband width, the penetration depth, R (or 1 − R) versus the number of pairs, and how many pairs reach a target reflectance.
The <b>stopband</b> is the continuous band around λ<sub>0</sub> with R ≥ 99% (the usual VCSEL convention; the threshold can be changed). It is zero until the mirror reaches 99% and widens with more pairs toward the
infinite-stack width (4λ<sub>0</sub>/π) arcsin[(n<sub>2</sub> − n<sub>1</sub>)/(n<sub>2</sub> + n<sub>1</sub>)], which is shown next to it.
<b>Insert into stack</b> adds the mirror to the design. As <i>Bottom DBR</i> or <i>Top DBR</i> it replaces the stack's existing bottom or top mirror group (or goes directly above the substrate / below the exit medium if there is none);
stand-alone mirrors (for designing a filter or coating on its own) are not inserted; use Save as design to keep one. Undo restores the previous stack.</p>
<h3>Mirror reflectance</h3>
<p>Reflectance spectra are computed for the <b>passive, as-grown</b> structure: active layers carry no gain. There is therefore no lasing pole and no
huge spike at the cavity wavelength. “Top DBR (from cavity)” is the reflectance of everything above the cavity, seen from the cavity layer next to the mirror.
“Bottom DBR (from cavity)” is everything below it, ending in the substrate. The whole-wafer views are what a reflectometer measures from the top or through the substrate. Where the incident medium itself absorbs strongly
(a GaAs substrate below about 870 nm), reflectance seen from inside it is not defined, and that part of the spectrum is left blank.</p>
<p>The table gives R<sub>max</sub> and where it occurs, and the R ≥ 99% stopband with its center (for whole-wafer spectra the narrow cavity dip is bridged).
The top of a stopband is very flat, so λ at R<sub>max</sub> can lie several nm from the design wavelength when the two mirror materials absorb differently:
the standing wave sits mainly in the low-index layers at the short-wavelength side of the band and in the high-index layers at the long-wavelength side.
The stopband center is the better measure of where a mirror is centered, and the laser locks to the cavity resonance, not to R<sub>max</sub>.</p>
<h3>Measured reflectance</h3>
<p><b>Load measured R(λ)…</b> on the Reflectance tab overlays a measured spectrum (two columns: wavelength in nm, µm or Å, and R as a fraction or in %, detected automatically)
on the computed whole-wafer spectrum from the top or from the substrate. The table compares the band where R ≥ 90% of its peak (cavity dip bridged), its center and the cavity dip,
with the RMS difference in R. <b>Fit thickness scale</b> finds one factor s that multiplies every layer thickness (not the exit medium or substrate) to best match the measurement,
by least squares over the measured range: a growth-rate calibration. Indices and absorption stay as in the design. <b>Apply s</b> writes it into the design (undoable).
The measured data are kept for the session only, not saved in the design. Not included yet: separate factors per material or mirror, and the incoherent reflection
from the back of a transparent polished substrate.</p>
<h3>Parameter sweep</h3>
<p>The <b>Gain &amp; Current</b> tab (optional, off by default) converts the threshold gain into threshold carrier density, current density and current with a gain curve for one quantum well (Coldren Tables 4.4 and 4.5, a fit to your own points, or custom fit parameters). Two routes: g(J), where J<sub>th</sub> = N<sub>w</sub>J<sub>w</sub>(g<sub>th</sub>), or g(N) with J<sub>w</sub> = qd(AN + BN² + CN³). Following Coldren, J = η<sub>i</sub>I/A is the current that reaches the wells, so I<sub>th</sub> = J<sub>th</sub>A/η<sub>i</sub>, with the same η<sub>i</sub> as the Results tab. An optional gain spectrum (measured CSV, or peak + FWHM) accounts for gain–mode detuning. The gain plot compares 1 to 7 wells in the same cavity, with Γ(N<sub>w</sub>) from a standing-wave roll-off (default) or linear in N<sub>w</sub>, as a quick screen before a full re-solve. It also gives first-order relaxation-resonance frequency, D- and K-factors and intrinsic f<sub>3dB</sub> (Coldren Ch. 5). The numbers reproduce Coldren's Table 5.1 VCSEL and Examples 4.7 and 4.8. With it off nothing else changes. See manual Section 14.</p>
<p><b>Interface roughness</b> (Results tab, optional, off by default) gives the interfaces an RMS roughness σ (e.g. from AFM), uniform or growing toward the top surface, with per-layer and per-group overrides. Each rough interface weakens its reflection (Debye–Waller: upper bound on the scattering loss; Névot–Croce: the no-loss limit), and the power removed appears as interface scattering in the internal loss. The Debye–Waller loss matches the total integrated scatter of scalar scattering theory, and Névot–Croce matches the Parratt recursion used in X-ray reflectometry. See manual Section 15.</p>
<p>The <b>Sweep</b> tab varies one input over a range and runs the full threshold analysis at every point: the repeats of a group (DBR pairs, wells),
a layer's thickness, composition x or y, absorption or doping, the thickness scale of one group or of the whole stack (a growth-rate error), a group's grading thickness,
the temperature or the design wavelength. An optional second input gives a family of curves (up to 8 values). Two results can be plotted at once (left and right axis);
the table and CSV hold every computed quantity. The lasing mode is followed continuously from the current design outwards. Click a point to see its values and
<b>Apply to design</b> (Undo reverts it). With <b>Re-tune to the design wavelength</b> ticked, the layers you pick (by default the marked ones) are scaled after each step so the
cold cavity resonates at λ<sub>design</sub> again; otherwise the resonance drifts off the mirrors' Bragg wavelength as the cavity changes. A layer cannot be both varied and re-tuned.</p>
<h3>Retarget λ…</h3>
<p>Moves the whole design to another wavelength: each layer keeps its optical thickness in waves, with dispersion, d<sub>new</sub> = d<sub>old</sub>(λ<sub>new</sub>/λ<sub>old</sub>)n(λ<sub>old</sub>)/n(λ<sub>new</sub>);
quantum wells and metals keep their physical thickness by default and the cavity is then tuned onto λ<sub>new</sub>. The preview compares the threshold before and after and checks each
layer's band gap against the new photon energy: passive layers at or within 0.1 eV of their gap are flagged, and the active layer's bulk gap is reported, since the well composition
(not the mirrors) sets where the gain is.</p>
<h3>Graded DBR interfaces</h3>
<p>A periodic group (e.g. an Al<sub>0.90</sub>Ga<sub>0.10</sub>As/GaAs DBR) can have graded interfaces, set in the group editor: <i>linear</i> or <i>bi-parabolic</i> (two parabolas, S-shaped, zero slope at both ends),
a grade thickness per interface and the number of sub-layers. Each interface inside the group, including those between periods, is replaced by a composition ramp centered on it
(each neighbor gives up half the grade thickness); the group's outer faces stay abrupt. The ramp is drawn as equal-thickness steps whose composition follows the profile, so the
transfer matrix sees the real index profile; doping and absorption come from the nearer layer. With <i>Keep Bragg period</i> (default) the uniform parts of the layers are scaled by one
factor so a period keeps its optical thickness at λ<sub>design</sub>, which keeps the stopband centered. Grading lowers the index contrast seen by the wave, so a graded mirror needs more
pairs for the same reflectance. The DBR Design tab has the same option. The Coldren penetration-depth and analytic-R formulas assume abrupt layers and are labeled so;
the transfer-matrix values include the grading. Old Vertical files get the explicit graded layers.</p>
<h3>Graded layers</h3>
<p>A single layer can be graded too: tick <i>Graded</i> in the layer editor and enter the composition at its bottom face (the usual x, y fields become the top face), the profile and the number of steps.
It stays one row in the stack, drawn with a color gradient, and the calculation uses that many equal-thickness sub-layers with the composition at each step's center, the same staircase as a graded group.
Use it for grades outside a periodic mirror: between a mirror and a cladding, or across a separate-confinement layer. A thickness in waves sets the optical thickness of the whole grade.
The editor shows the band gap at both faces and n of the first and last step.</p>
<h3>Cavity tuning (Vertical's Marks / Force Wave)</h3>
<p>Tick <i>Marked</i> on the layers that may change (for example the two cavity spacers), then press <b>Tune cavity</b>. All marked thicknesses are scaled by a
common factor until the cold-cavity resonance falls exactly on the design wavelength. With no marked layers, the cavity spacers between the mirrors are used.</p>
<h3>Center wells</h3>
<p>Tune cavity fixes the resonance but not where the wells sit in the standing wave. After adding a layer on one side of the wells (e.g. an electron-blocking layer),
mark one layer above the wells and one below them and press <b>Center wells</b>: the upper layer is scaled to slide the wells onto a standing-wave peak (maximum Γ<sub>enh</sub>),
and the lower layer is re-tuned after every step so the cavity stays resonant at λ<sub>design</sub>.
The menu offers a second choice, <b>Minimize g<sub>th</sub></b>: the same slide, but each trial position gets a full threshold solve, so the change of Γ and the absorption of the layers
that move (for example lossy p-GaN) are included; it keeps the cavity order and is slower. When the wells span more than about half a standing-wave period (λ/2n), they cannot all sit
on one peak and Γ<sub>enh</sub> hardly depends on where the block is; a note then suggests splitting the wells into groups on neighboring peaks (periodic gain).</p>
<h3>Longitudinal modes</h3>
<p><b>List modes</b> at the bottom of the Results tab finds every Fabry–Pérot resonance of the passive cavity inside the mirror stopband (both mirrors R ≥ 99%, seen from the cavity),
plus the nearest one outside it on each side, and solves the exact threshold of each with the same solver as the main analysis. It gives the mode spacing, each mode's g<sub>th</sub>, Γ, Γ<sub>enh</sub>
and α<sub>m</sub>, and g<sub>th</sub> relative to the main mode; when the Gain &amp; Current tab has a gain spectrum, each threshold is divided by the relative gain S(λ) at that mode.
<b>Limitations:</b> the gain is the same at every wavelength (or a fixed-shape spectrum); its change with carrier density, the carrier-induced index change, spatial hole burning,
heating and transverse modes are not included. Modes far outside the stopband would need g<sub>th</sub> above 2×10⁴ cm⁻¹ and get the cold-cavity estimate α<sub>total</sub>/Γ instead.
It is meant for the mode spacing and for how strongly the mirrors and cavity alone favor the main mode.</p>

<h3>Loss from the material table, or your own</h3>
<p>Each model-mode layer has a <i>Real index only (k = 0)</i> box. It drops the material table's extinction coefficient so the layer's loss comes only from the α (or k) you enter. Use it when the
table's k does not fit your films, for example deposited dielectrics near their absorption edge. The ITO model is real-index only by design: enter α for your deposition.</p>
<h3>Materials tab</h3>
<p>Plots n and k of any material versus wavelength, with the band gap marked, and gives n, k (and α = 4πk/λ) at one wavelength typed in the <i>n, k at λ</i> box.
The table lists the model, its range and every reference for the selected material.
Besides the AlGaAs, InGaAs, AlGaInP and InP-based alloys, the database includes AlGaAsSb/AlAsSb lattice-matched to InP (Adachi 1987), GaN and AlInN fitted to the Meijo measurements (Miyoshi et al. 2018, the default for GaN VCSELs), AlGaN/InGaN/AlInN alternatives, oxidized AlAs (AlOx, Knopp 1998), ITO (Synowicki 1998), and the common dielectrics and metals.
Note that the default AlGaAs model (Afromowitz) has a logarithmic term that gives n a sharp cusp exactly at the direct gap and k a step from zero.
Real material has a rounded edge, so features within a few nm of a GaAs or AlGaAs band edge are exaggerated. Below the gap, where VCSEL mirrors and cavities operate, the cusp has no effect; for the most accurate below-gap AlGaAs indices use the Gehrsitz model.</p>

<h2>Comparison with Vertical</h2>
<p>For the ECE 577 final-project structure, imported directly from its <code>.vrt</code> file, this program gives the same threshold gain and lasing wavelength as
Vertical (2111.42 cm⁻¹ at 980.000 nm). The transfer matrix agrees to 5–6 digits. Vertical evaluates some quantities with simple numerical rules:</p>
<ul>
<li>It samples |E|² every 0.1 nm in active layers and sums the samples, including both end points.</li>
<li>It measures Γ<sub>enh</sub> against half the <i>global</i> peak of |E|² rather than the local standing-wave mean.</li>
<li>It splits the transmission between top and bottom in proportion to |E|² at each boundary.</li>
</ul>
<p>The <b>Vertical convention</b> column on the Results tab reproduces these rules. It matches Vertical's Results dialog to about 0.1%, which is useful for checking older work.
The main <b>Value</b> column is the exact energy balance. It is the one to use for new designs: Γ<sub>enh</sub> differs by about 1%, and the top/bottom split
differs whenever the exit medium and substrate indices differ.</p>
<p>The <code>.vrt</code> importer reads the layer tree, repetitions, indices, thicknesses, absorption, doping and layer types.
Objects left in Vertical's “Extra” area are ignored. Indices are kept fixed at the values stored in the file. Switch a layer to <i>Material model</i> to use the dispersive database instead.</p>

<h2>Using the engine from Python</h2>
<p>The same engine runs in plain Python or Jupyter (it needs only numpy):</p>
<span class="eq">from vcsel_sim.vrt import read_vrt<br>from vcsel_sim.laser import analyze, reflectance_spectrum<br>s = read_vrt(open("design.vrt","rb").read())<br>a = analyze(s); print(a.threshold_gain, a.wavelength)</span>

<h2>Building the stack visually</h2>
<p>The stack panel has two views. <b>☰ List</b> is the tree, as in Vertical. <b>▤ Diagram</b> draws the stack as blocks, with block height following layer thickness (or equal heights), each group drawn once with its repeat count, and a to-scale strip of the whole wafer on the right (every repeat drawn; the blue bar marks the selection). Click a block or the strip to select it and open its editor. Drag blocks to reorder them, drag a layer onto a group header to put it inside the group, and drag the chips at the top (layer, DBR pairs, QW + barrier, spacer, empty group, oxide) into the stack to add new pieces. ⇔ widens the panel, and <b>Hide</b> on the properties panel gives the stack the full height. <b>Heights: fit panel</b> (default) shrinks the blocks to fit the panel, but never below a readable row (about 15 px, with smaller text on short rows); a stack with more rows than that scrolls. The selected block has a black and white outline. <b>PNG</b> / <b>SVG</b> download a labeled drawing of the stack (each group drawn once with ×N). The toolbar buttons (duplicate, move, delete) work in both views.</p>
<p>While the layer editor is open, the layer or group being edited is marked by a faint blue band on the Field &amp; Index plot.</p>
<h2>Plots</h2>
<p>The bar above each plot has <b>Zoom</b> (drag a box), <b>Pan</b>, <b>+</b> / <b>−</b>, <b>Reset</b> and <b>PNG</b> / <b>SVG</b> export (PNG at 4× resolution). Double-clicking inside a plot does the same as Reset.
Legends sit inside the plot, in the corner that covers the least of the curves; when every corner would hide part of a curve (for example the dense phase plots) the legend moves below the plot. The <i>Legend</i> box turns it off.</p>
<p>The DBR Design tab draws the mirror it designs and can export it as a layer CSV or save it as a design file.</p>

<h2>Temperature</h2>
<p>The <b>T</b> box in the toolbar sets the structure temperature. It is used by temperature-dependent materials, currently <b>AlGaAs (Gehrsitz, temperature)</b>: Gehrsitz et al., J. Appl. Phys. 87, 7825 (2000), accurate to about 10<sup>−3</sup> below the direct gap, with dn/dT of about 2.6–3.5×10<sup>−4</sup>/K for GaAs and 1.3×10<sup>−4</sup>/K for AlAs near 1 µm (Talghader &amp; Smith, APL 66, 335 (1995), measured 2.67 and 1.43×10<sup>−4</sup>/K). Build the DBRs and cavity from that material and change T to see the resonance tune (about 0.06 nm/K for a 980 nm GaAs/AlGaAs cavity). Layers given in waves are converted to nm at 23 °C, so they stay physically fixed as T changes; thermal expansion (about 6×10<sup>−6</sup>/K) is not included. Other materials ignore T. The model has no index at and above each composition's direct (Γ) gap, taken as the GaAs gap at the structure temperature plus 1.155x + 0.37x² eV (D. E. Aspnes et al., J. Appl. Phys. 60, 754 (1986)); the E<sub>g</sub>(Γ) shown in the layer editor is this gap. Keep absorbing GaAs contact or substrate layers on the Afromowitz AlGaAs model. Because the gap falls by about 0.45 meV/K, a low-Al layer close to its gap can become undefined when T is raised (for example Al<sub>0.12</sub>Ga<sub>0.88</sub>As at 795 nm above about 50 °C); the analysis then stops with a message naming the layer.</p>

<h2>Absorption from doping (optional)</h2>
<p>For n-type and p-type layers, <b>Absorption α → From doping</b> replaces the typed α with free-carrier absorption
α = σ·N, where N is the layer's doping and σ the cross-section of electrons (n-type) or holes (p-type) for the material family at the
wavelength. Manual α stays the default. Enter your own σ in the layer editor to override the literature value. Active layers always use the manual α.</p>
<ul>
<li><b>AlGaAs, InGaAs</b>: σ<sub>n</sub> = 3×10⁻¹⁸ cm², σ<sub>p</sub> = 7×10⁻¹⁸ cm² (H. C. Casey, Jr., J. Appl. Phys. 49, 3684 (1978), eq. 9, GaAs near the gap at room temperature, also applied to AlGaAs).
Other published pairs are 5 / 11 (see Debernardi et al., IEEE JSTQE 25, 1700914 (2019)).</li>
<li><b>InP, InGaAsP, InAlGaAs</b>: holes (intervalence band absorption) 14×10⁻¹⁸ cm² at 1.3 µm and 20×10⁻¹⁸ cm² at 1.5 µm
(H. C. Casey, Jr. and P. L. Carter, Appl. Phys. Lett. 44, 82 (1984)) and 25×10⁻¹⁸ cm² at 1.6 µm (C. H. Henry et al., IEEE J. Quantum Electron. QE-19, 947 (1983), who measured the same
values in InP, In<sub>0.53</sub>Ga<sub>0.47</sub>As and GaAs, so they apply across the lattice-matched quaternary), linear in between and held constant outside;
J. Taylor and V. Tolstikhin, J. Appl. Phys. 87, 1054 (2000) reproduce them with a 6×6 Luttinger–Kohn model.
Electrons: W. Walukiewicz et al., J. Appl. Phys. 51, 2659 (1980), Table III (n-InP, 300 K, 10 µm, uncompensated), with the optical-phonon, ionized-impurity and
acoustic-phonon parts scaled to the design wavelength as λ<sup>2.5</sup>, λ<sup>3.5</sup> and λ<sup>1.5</sup> (their eq. 2). Impurity scattering grows faster than n, so σ
depends on the doping: about 0.7×10⁻¹⁸ cm² at 1.55 µm and 10¹⁸ cm⁻³. The InP value is also used for the lattice-matched alloys.</li>
<li><b>GaN, AlGaN, InGaN, AlInN, AlN</b> (the alloys take the GaN values, an estimate): electrons use the phonon-assisted cross-section of E. Kioupakis, P. Rinke and C. G. Van de Walle, Appl. Phys. Express 3, 082101 (2010)
(Table I fit, 380–680 nm, light polarized in the c-plane), about 0.6×10⁻¹⁸ cm² at 450 nm, which matches the measurement of S. Pimputkar et al., J. Cryst. Growth 432, 49 (2015).
In Mg-doped layers most of the loss is absorption by holes bound to activated Mg acceptors rather than by free holes, so enter the <b>Mg concentration</b> as the doping.
Two values are offered: the measurement of D. Sizov, R. Bhat and C. Zah, J. Appl. Phys. 113, 203108 (2013), about 1×10⁻¹⁷ cm² per Mg atom in an annealed (activated, hydrogen-free) layer, where most Mg stays un-ionized, so it multiplies the Mg concentration; weakly dependent on wavelength
and temperature and isotropic (default), and the first-principles free + bound hole cross-section of Kioupakis et al. (2010) (0.9×10⁻¹⁸ cm² at 450 nm), about ten times smaller.</li>
<li><b>AlGaInP</b>: estimate only (no direct measurement found), interpolated between the binaries as is common for this alloy. Electrons: between the GaAs value
(Casey, scaled by (λ/870 nm)²) at x = 0 and n-GaP at x = 0.51, linear in x/0.51. The GaP value is from W. G. Spitzer et al., J. Phys. Chem. Solids 11, 339 (1959), 295 K:
about 40 cm⁻¹ at 1.2 µm for n = 10¹⁸ cm⁻³, rising as λ<sup>1.56</sup>, extrapolated to shorter wavelengths (about 1.5×10⁻¹⁷ cm² at 650 nm). Electrons in the indirect X valleys of
Al-rich AlGaInP absorb much more than in GaAs. Holes: the GaAs value scaled by (λ/870 nm)².</li></ul>
<p>Typing a doping into an n- or p-type layer whose material has a model switches that layer to “From doping”. Doping in the active region and injected carriers are not included,
nor is the near-band-edge (Urbach) absorption of heavily doped GaN, which matters below about 420 nm.</p>

<h2>Aperture (Phase 2, Stages A–B, optional)</h2>
<p>The <b>Aperture</b> tab adds the lateral waveguide of an oxide, air-gap, buried-tunnel-junction or dielectric aperture. You keep one design; for each aperture layer you choose how it differs outside the aperture (oxidized to AlO<sub>x</sub>, air, absent, or another material) or, for a dielectric aperture, inside it. The core and cladding stacks are each solved with the 1D engine; their resonances λ<sub>core</sub> and λ<sub>clad</sub> give the lateral index step (effective index method, G. R. Hadley, Opt. Lett. 20, 1483 (1995)), here in the effective-frequency form with the n·n<sub>g</sub> weighting that includes material dispersion (H. Wenzel and H.-J. Wünsche, IEEE J. Quantum Electron. 33, 1156 (1997)):
n<sub>eff,core</sub>² − n<sub>eff,clad</sub>² = ν<sub>core</sub> − ν<sub>clad</sub> ≈ 2⟨n n<sub>g</sub>⟩Δλ/λ, Δλ = λ<sub>core</sub> − λ<sub>clad</sub>; Δλ &gt; 0 is index guiding, Δλ &lt; 0 anti-guiding. The <i>Hadley</i> option uses ⟨n²⟩ instead (Δn<sub>eff</sub>/n<sub>eff</sub> = Δλ/λ).
The lateral modes are the LP<sub>lm</sub> modes of a step-index cylinder (D. Gloge, Appl. Opt. 10, 2252 (1971); A. W. Snyder and J. D. Love, <i>Optical Waveguide Theory</i> (1983)), solved directly for their wavelengths, with lateral confinement, transverse-mode spacing and a threshold per mode (gain in the core wells only; first-order effective frequency). Checked against an exact separable 3D case, a finite-difference mode solver and the Sandia thin-oxide VCSEL analysis (D. K. Serkland, G. R. Hadley, K. D. Choquette et al., 2000). Optional <i>Full solver</i> (Stage B): a scalar eigenmode expansion of the whole cavity (Bessel basis with a perfectly matched layer, as in CAMFR: P. Bienstman and R. Baets, Opt. Quantum Electron. 33, 327 (2001)) adds the diffraction and scattering loss at the aperture edge per mode; checked against the benchmark of P. Bienstman et al., IEEE J. Quantum Electron. 37, 1618 (2001). Not yet included: leaky modes of anti-guiding apertures and rough-sidewall scattering. Each mode is shown as a 2D map, a 3D surface and a line cut (click the map to place the line). Manual, Sections 4.11 and 16.</p> Optional mesa sidewall roughness (RMS σ, correlation length L<sub>c</sub>): first-order volume-current scattering (J. P. R. Lacey and F. P. Payne, IEE Proc. J 137, 282 (1990); M. Borselli, T. J. Johnson and O. Painter, Opt. Express 13, 1515 (2005)) with the high-contrast correction of S. G. Johnson et al., Appl. Phys. B 81, 283 (2005).

<h2>Planned</h2>
<ul><li>Phase 2, next stages: anti-guided leaky modes (Stage B); lateral photon–carrier overlap, near and far field (Stage C); curved-mirror and external-cavity designs (Stage D).</li>
<li>Interface roughness: a correlation length (between the Debye–Waller and Névot–Croce limits) and roughness replicated from one interface to the next.</li>
<li>Optional carrier-induced absorption (IVBA) in the active region, if it can be modeled reliably.</li>
<li>Gain spectra that change with carrier density, g(λ, N) (today a gain spectrum has a fixed shape); more built-in gain curves, including other temperatures.</li>
<li>More temperature-dependent materials; refine the nitride and InP free-carrier cross-sections (wavelength dependence, near-edge absorption of doped GaN).</li></ul>
`;
