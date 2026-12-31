# 4D-STEM Tableaux

**Run it in your browser: <https://david-a-muller.github.io/4D-Tableaux/>**

Single-file web page (`index.html`, no dependencies) that simulates 4D-STEM data from a simple object. It has two tabs.

## Tableaux tab

- a **diffraction tableau**: the diffraction pattern at each of rows × columns probe positions;
- a **vBF tableau**: the virtual bright-field image at each of rows × columns detector pixels;
- a **Fourier transform of the vBF tableau**: |FT over R_p| of each vBF image against Q_p, one tile per detector pixel. For a weak object this is the object spectrum times the aperture overlap function T(K_f, Q_p) of C3P-0, and it changes shape with detector pixel. By default each tile is divided by the object's spectrum so the overlap function shows alone (switch off in the sidebar); the "Bright-field disk outline" option draws the aperture shifted by ±K_f. Single atoms give the cleanest overlap functions; a smooth object such as the duck limits them to its own bandwidth;
- a **Q_p tableau**: the 4D data Fourier-transformed over the probe position and sliced the other way, one map over K_f for each fixed spatial frequency Q_p (rows × columns of Q_p, set under "Q_p tableau"). For a weak object each tile is the object's spectrum times the aperture overlap function T(K_f, Q_p): the lens-shaped regions where the bright-field disk overlaps a disk shifted by ±Q_p, with the aberration fringes inside them. The Q_p = 0 term (unscattered beam and dose) is removed, as in the vBF Fourier tableau, so that tile is blank; for a weak object what remains of it is zero because T(K_f, 0) = 0. Each tile costs three FFTs (a convolution over K_f, checked against the brute-force route in the test script). Single-layer objects only; the card says so when two layers at different depth are selected;
- a **sinogram tableau** (third way to slice the data, Ma et al. 2026, Fig. 4): each tile is I(K_x, R_x) for one scan line R_y (tableau row) and one detector row K_y (tableau column). Horizontal axis is K_x, vertical axis is the scan position x (up = +x). A point object traces a line R_x = R_0 − C1·θ_x (θ = λK_x), so the slope measures depth and vanishes at focus. It uses the scan window and detector half-width of the diffraction tableau; its own rows and columns are set under "Sinogram tableau". It needs one vBF image per detector pixel in each chosen detector row, so large settings are slower.

The two tableaux sit side by side when the window is wide enough. A setup panel shows the object (with each probe position as a coloured circle of the probe radius |C1|α and a cross), the probe, and the mean detector pattern. Each circle's colour is the border colour of its diffraction tile. Hovering a tile reads out values and highlights the matching position in the setup panel.

## Scan movie tab

Draw a line on the object (drag, or type start and end coordinates in Å), set the number of scan positions and the dwell time, and the probe steps along the line while the diffraction pattern updates. Probe positions are not snapped to pixels. The movie loops, with Play/Pause and a frame slider. Axes labels and numbers can be switched on (off by default). The two-panel movie can be saved as:

- **GIF**, looping forever (written by the page itself; one shared 256-colour palette; delay = dwell time rounded to 10 ms, minimum 20 ms);
- **WebM** and **MP4**, recorded in real time by the browser's media recorder (repeated until at least 3 s; which formats are offered depends on the browser). Convert with ffmpeg for other formats.

An export-size option (1× or 2×) applies to all three.

## Objects

- **Single atom**, **Two atoms** (separation, in-plane rotation, and depth of the 2nd atom below the first, in nm);
- **Duck** (fraction of the field of view);
- **MoS₂ monolayer**: 2H-MoS₂ seen along [001], a = 3.16 Å, a Mo column at each lattice point and an S₂ column (two stacked S atoms) at (a₁ + a₂)/3, 1.82 Å from the Mo, with strengths Mo 1 and S₂ 0.75. The lattice is periodic and covers the whole field of view: an orthohexagonal cell (a × a√3) is repeated n_x × n_y times, with the counts chosen to minimise the strain (13 × 7 cells at 40 Å, a_x −2.6 %, a_y +4.4 %; the sidebar reports it). In-plane rotation and the fraction control are not offered, since they would break periodicity. A field of view of 44 Å fits to about 0.5 % (14 × 8 cells). In the Q_p tableau the tiles sit on the reciprocal lattice, laid out as a map with alternate columns offset by half a tile (3 × 3 gives Q_p = 0 and the six first-order reflections; the half-width is ignored). In the vBF Fourier tableau each reflection is drawn as an enlarged spot. A qualitative projected-potential model, not a multislice calculation;
- **Two ducks (2nd flipped)**: the second duck is the first mirrored left to right. Controls: distance between the ducks (Å, positive or negative; a negative value swaps their sides), in-plane rotation of the pair (degrees, counter-clockwise), and depth of the 2nd duck (nm). With zero distance and zero depth they overlap into a two-headed duck;
- a loaded file: an image, a CSV/text array or a 2D `.npy` file (a dropped file also works), fitted into the chosen fraction of the field of view.

For a depth above zero the second object lies that far downstream of the first, with the probe focus C1 defined at the first. The wave is propagated by the Fresnel factor exp(−iπλΔz|K|²) between the two layers. The mean pattern in the detector panel has no closed form then, so it is averaged over an 8 × 8 grid of probe positions (marked "sampled"). The object panel shows the projected (summed) phase.

## Settings and defaults

Defaults: duck filling 0.5 of the field of view, peak phase 0.7 rad, t = exp(iφ), 300 kV, α = 30 mrad, C1 = +30 nm, 256 × 256 grid, 40 Å field of view, 3 × 3 tableaux, 25 Å scan window, detector half-width 1.1 K_max, inferno colour map, linear diffraction scale, common 0-to-max vBF scale, bright-field disk outline off. Astigmatism A1 and its angle, C3, and the Display options (colour map, scales, tile size, units, outlines, caption) are in the sidebar. At 30 mrad and 300 kV, K_max × field of view must stay at or below N/4 to avoid aliasing; the page warns if not.

Figures export as PNG, SVG and vector PDF.

## Conventions and tests

Optics and sign conventions follow C3P-0 (Krivanek aberrations, C1 > 0 overfocus, A = A_p exp(−iχ), y up in every panel). In the weak-phase limit the vBF tiles reproduce C3P-0's T(K_f, Q_p).

Regression test: `node test_core.js index.html`. It checks that the diffraction and vBF routes agree (for one layer and for two layers at different depth), that each pattern sums to 1, that the mean pattern matches the average over probe positions, that depth → 0 reproduces the one-layer object, that the weak-phase tiles match C3P-0, that the sinogram trajectory follows R = −C1·θ, that the vBF transform equals a direct DFT, that the fixed-Q_p map equals the brute-force route (the core still returns the full Q_p = 0 map, the bright-field disk, which the page blanks), that the MoS₂ lattice is periodic over one cell with modest strain and Mo stronger than S₂, that its Q_p tiles sit on strong reflections and are symmetric, and that the detector lattices are symmetric.

## Hosting

Put `index.html` at the root of a repository, or in a subfolder of one that already has GitHub Pages turned on. Settings → Pages → Deploy from a branch → `main` / root.

Developed by David A. Muller and Claude. MIT License.
