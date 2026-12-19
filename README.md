# 4D-STEM Tableaux

Single-file web page (`index.html`, no dependencies) that simulates 4D-STEM data from a simple object and shows it two ways:

- a **diffraction tableau**: the diffraction pattern at each of rows × columns probe positions;
- a **vBF tableau**: the virtual bright-field image at each of rows × columns detector pixels.

**Live version:** <https://david-a-muller.github.io/4D-Tableaux/>

Choose a single atom, two atoms or a duck, or load an image, a CSV/text array or a 2D `.npy` file. Set the defocus C1, the astigmatism A1 and its angle (and C3 if wanted), the beam energy and convergence angle. Figures export as PNG, SVG and vector PDF.

Optics and sign conventions follow C3P-0 (Krivanek aberrations, C1 > 0 overfocus, A = A_p exp(-i chi), y up). In the weak-phase limit the vBF tiles reproduce C3P-0's T(K_f, Q_p). `test_core.js` checks this and the agreement of the two exact routes: `node test_core.js index.html`.

Developed by David A. Muller and Claude. MIT License.
