# Fourier maps

Browser tool for Fourier contour maps (Fo-Fc, Fo, Fc) and Patterson maps from a CIF with reflection data,
or from a SHELX `.res` / `.ins` together with its `.hkl`.
No server, no build step: unzip, keep the folder structure, open `index.html`.

```
fourier-maps/
  index.html
  static/css/style.css
  static/js/{cif,hkl-parser,scattering-factors,dispersion-table,hall-symbol-parser,hall-symbols-data,map,shelx,app,simulate,orient,profile,readout,info,patterson,ui,touch,fullscreen}.js
```

Reads `_shelx_hkl_file`, `_refln` and `_diffrn_refln` data. Fc is computed from the model in the CIF
(IT92 form factors, anisotropic ADPs, f', f'', special positions); weights follow `_refine_ls_weighting_details`.

OMIT h k l lines (in a .res / .ins, or in the `_shelx_res_file` of a CIF) leave those reflections out, as in SHELXL.

## Section plane

The plane goes through three sites; they must be at different places and not on one line (largest angle of the triangle below 178°). Otherwise the plane is not changed: the lists go back to the last plane and the log says why. The same holds for Cmd/Ctrl/Alt + click picks.

The plane lists offer the non-H atoms (H and D only when there are fewer than three other atoms) and the Q peaks. Atoms that give no plane with the two atoms chosen in the other lists (on one line with them, or at the same place) are greyed out; a note under the lists names them.

An atom chosen twice (or three times) in the lists stands for another symmetry image of it: the one closest to the other plane atoms, i.e. from the same molecule, that is not at the same place and not on a line with them. The log names it with its symmetry operator, e.g. `Atom 3: N1′ = symmetry image (y-1/4, x+1/4, -z+1/4), 2.00 Å from Cu1` (Cu1, N1, N1 gives the CuN₄ plane). For a particular image, pick it in the map with Cmd/Ctrl/Alt + click (with *Atoms: Molecule* all images around are visible).

## Scale factor

The scale between Fo² and Fc² is fitted as SHELXL does it (overall scale factor, OSF): Fc² is scaled onto Fo² by minimising Σw(Fo² − k·Fc²)² with the weights of the file. Fitting the other way round (Fo² onto Fc²) agrees for a good model, but for an incomplete one it puts Fo too low, and the difference map then shows negative density on all atoms.

## Separate reflection file

A CIF without reflections (e.g. from the COD) can be combined with a reflection file: a SHELX .hkl (HKLF 4) or a CIF-format list with a `_refln` loop (.fcf, the .hkl of the COD, also as .txt). Drop or select both; one after the other works too. The kind of file is recognised by its content. A separate reflection file also replaces the reflections stored in a CIF, and it can go with a .res / .ins as well (an .fcf is taken as it is, without the HKLF matrix).

## SHELX .res / .ins + .hkl

Select both files in *Open file*, or drop them together (one after the other works too: the first waits for its partner; a new .res of the same name reuses the .hkl). If both a .res and a .ins are given, the .res is used.

- Read: CELL, ZERR, LATT + SYMM (expanded to all operators), SFAC (short and long form), DISP, UNIT, FVAR, the first WGHT, TEMP, SIZE, OMIT, HKLF 4 (with matrix and scale), PART, RESI, the atoms and the REM lines with R1, wR2, GooF and parameters. Restraints, AFIX and the like are not needed and skipped.
- Atoms: free variables (21.0, −21.0, 10.5, …) are resolved with FVAR; negative Uiso of riding H atoms becomes |U| × Ueq of the atom before; the SHELX sof (which contains the site multiplicity) is turned into the chemical occupancy.
- f′, f″: from DISP if given, otherwise from International Tables Vol. C Table 4.2.6.8 for the wavelength in CELL (within 1 %: Cu, Mo, Ag Kα and the other laboratory lines), the same values SHELXL uses. Three misprinted signs of the book are corrected (see `dispersion-table.js`). Other wavelengths without DISP: f′ = f″ = 0, with a note in the log.
- Structure card: only what the file holds or what follows from it. Space group (from the operators, compared with the 530 Hall settings), formula, formula weight, F(000) and density (from UNIT and Z) are marked *(calc.)*. R values of the file are shown as ".res".
- Q peaks (also after END) are kept apart from the atoms. They are listed in the log (height, nearest atom) and drawn as small crosses in the map. They can define the plane (Plane card, group "Q peaks"; also Ctrl/Cmd + click) and end a profile line.
- *Q peaks* card: tick peaks (one by one, or all above a height) and choose their element; *Use ticked peaks in Fc* recomputes everything with them as atoms (occupancy 1, Uiso 0.05). They then also show up in the Model card, so the simulated refinement works with them too.
- Only Q peaks (fresh from the structure solution): the peaks above the largest gap in height are ticked from the start (element from their SFAC number, usually C), so there are phases and a Fourier map; such a model is scaled with a plain |F| fit.
- No atoms and no Q peaks (a .ins before the solution): the Patterson map only (Wilson scaling from UNIT); the Fourier tab is switched off.
- Bonds follow the PART rules of SHELXL (also for `_atom_site_disorder_group` in a CIF): different non-zero parts are not bonded.
- Not applied: HKLF 5 (twin components), BASF, EXTI, SWAT. In a .res the first WGHT already holds SHELXL's suggestion for the next cycle, so wR2 can differ slightly from the REM value.

Live view: after loading a CIF the Fo and Fc densities are computed once as a 3D grid (FFT, a few tenths of a second).
Sections (plane atoms, offset, width, grid, map type, contour step, colours) are then cut out of that grid by tricubic
interpolation in a few milliseconds, so the map follows every control without a calculate button. Only a change of the
resolution limit recomputes the 3D grid.

Atoms in the map (Plane card): *Off* (density only), *In slab* (atoms and bonds within the atom slab) or *Molecule* (in addition the whole bonded molecule as a pale skeleton with names).

Map colours: the difference map Fo − Fc is drawn in green (+) and red (−, dashed); it is on by default. A density map can be switched on below it (*Density map*: Fo, 2Fo − Fc, Fc, or Fo / Fc absolute with F000), blue by default, positive levels only. Each map has its own contour step and its own opacity (lines and shading; 0 % hides it), Fo − Fc separately for + and − (*Link + and −* moves both sliders together); there is no zero line. The three colours can be changed with the colour pickers in the View card (*Default* resets them); they also apply to the Patterson tab and are remembered in the browser. *Fade away from atoms* (Plane card) makes the map paler away from the atoms shown in the map (Atoms: In slab or Molecule): unchanged within 1.6 Å of an atom, faded by the slider value beyond 2.4 Å; only the display changes, and density that is not in the model yet is faded as well.

Display (View card): *Colour* (coloured lines), *Colour + shading* (the default; shaded density below the lines: the difference map, or the density map when the difference map is off; full colour at *Colour scale ±* in the Map card: Auto follows the strongest point of the section, moving the slider fixes the value, separately for Fo − Fc and the density map and kept across files) and *Black / white* (for print: difference map black, solid + and dashed −, density map grey). The Patterson tab uses the same colours: P(Fo²) and P(Fc²) in the density-map colour, the difference Patterson in the Fo − Fc colours; Harker lines are dark gold there.

Mouse: drag the map to pan, wheel to zoom around the pointer, double-click to reset the view.

Performance: while dragging or moving a slider a cheap preview is drawn (coarser grid, trilinear); the full-quality map follows 150 ms after the last change. Atoms are generated for the visible region only, so panning never runs out of atoms.

The map type *2Fo − Fc* (relative) is the Fo map plus the Fo − Fc map: atoms of the model keep their height, missing atoms come out about twice as strong as in the Fo map. With a partial model it shows the framework and the gaps in one picture.

## Structure information and read-out

Under the file field: a short line (formula, space group, Z) and the **Structure** card with cell, space group (with number, Hall symbol, crystal system, number of operations, centrosymmetric or not), composition (formula, formula weight, Z, F(000), calculated density, content of the asymmetric unit), the measurement (temperature, radiation, reflections, resolution, Rint) and the refinement (R1, wR2, GooF, parameters; values of this tool next to those of the CIF). *Copy* puts all lines on the clipboard. Missing items are left out.

Under the map: a live read-out with the fractional coordinates at the pointer and the density of the shown map (Fourier tab), or the Patterson value (Patterson tab).

## Turning the section

The plane atoms of the list are only a starting point. **Cmd / Ctrl / Alt + drag** turns the section around the midpoint of its three atoms (dragging over the whole width = 180°); the map is cut from the 3D grid, so any plane works. While the key is held (or with *Atoms: Molecule* in the Plane card) the bonded molecule around the centre is drawn as a pale skeleton with atom names, also the parts outside the atom slab, so you can see which atoms you are looking at. **Cmd / Ctrl / Alt + click** picks atoms (the clicked symmetry images); the third pick defines a new plane and brings it into the picture plane. *Reset tilt* turns back; choosing atoms from the lists goes back to a plane through those atoms. The log shows the angle against the atom plane. Plain click / Shift+click still add / remove atoms of the model in the simulated refinement.

## Profile

**Shift + drag** on the map from atom to atom draws a line; the ends snap to atoms (also to atoms of the molecule beside the section, which is shown while Shift is held). A strip below the map shows the electron density along the line (ρ(Fo), ρ(Fc) and Δρ = ρ(Fo) − ρ(Fc), in e/Å³ over Å, with the atoms near the line marked; relative to the cell mean unless an absolute map type with F000 is chosen). Peak heights depend on Z, ADP and resolution, they are not electron counts. The profile is cut from the 3D grid, so a bond that leaves the plane works too. Extension continues the line beyond both atoms. Hovering the strip moves a marker on the line in the map and vice versa; the × at the top right (or *Clear line*) removes it. The log lists ρ(Fo), ρ(Fc) and Δρ at the atom centres. The line goes with the section: if you change *Offset* (Fourier) or *Position* (Patterson), the line moves by the same amount, so the profile shows the same line in the neighbouring plane (the strip says how far it has moved). The curves follow the map type (absolute types include F000) and the partial model of the simulated refinement. The curves use the map colours: ρ(Fo) in the density-map colour, ρ(Fc) grey dashed, Δρ in the Fo − Fc colours (+ colour above zero, − colour below).

The Patterson tab has the same profile. The line snaps to the vector rings and the origin peaks; the strip shows P(Fo²), P(Fc²) and ΔP = P(Fo²) − P(Fc²) in the unit chosen in the Map card, and along a cell axis a second axis in fractional coordinates (read a coordinate off a Harker line). *Clip origin peak* leaves the origin peak out of the height axis.

## Simulated refinement (Model card, Fourier tab)

Teaching mode, no real refinement. Switch on *Simulate refinement*: only the atoms ticked in the model list contribute to Fc
(start: the heaviest element). The other atoms are still in Fo, so they show up as peaks in Fo-Fc. Add atoms step by step
(click a peak in the map, click an atom in the list, or *+ strongest peak*; Shift+click removes an atom) and watch the peaks
disappear and R1 / wR2 fall. Positions and ADPs always come from the CIF.
- Fo keeps the scale of the full model, so the difference map is easy to read. *Refit scale* fits the scale factor again after every step.
- The phases of the Fo map come from the partial model (model bias, as in a real structure solution). The H atoms stay as weak peaks after *Non-H*.
- *Auto contour step* (on by default) sets the contour step after every change of the model, so that the strongest missing peak gets about 12 lines; moving the contour slider by hand switches it off.
- Missing atoms can be drawn as dashed rings (*Show missing atoms*) or hidden. The log lists the strongest Fo-Fc densities at the missing
  atoms and the R1 of the last steps. *Undo* goes back one step.
- The Model card moves with the tab. In the Patterson tab the Fc² and Fo²−Fc² maps are computed from the partial model, so Fo²−Fc² shows the vectors that are still missing.

## Layout

Like the other tools: the controls are in a sidebar on the left (full window height, scrolls on its own), the map uses the rest of the window. The cards in the sidebar can be folded (click the title; the state is remembered in the browser). The Model card moves with the tab and is the last card of the sidebar. Drop a CIF anywhere in the window (or use *Open CIF*).

## Patterson tab

Second tab next to the Fourier map. P(u,v,w) = 1/V · Σ |F|² cos 2π(hu+kv+lw) (F000 left out), computed once as a 3D grid like the Fourier density.
- Coefficients: |F|² (origin peak = 100 %) or sharpened E²−1 (Wilson-normalised, units of σ); maps from Fo², Fc² or Fo²−Fc².
- Sections u, v or w = const at any position (0 … 1); the cursor shows u v w and the map value; the log lists the highest peaks of the section.
- Harker elements are derived from the symmetry operators of the CIF (rotation/screw axes → Harker planes, mirror/glide planes → Harker lines)
  and drawn into the section (orange dashed = plane, green = line / point; thick orange frame = the section itself is a Harker section).
  The element buttons jump to a matching section (e.g. P2₁/c: v = ½ plane and [0, v, ½] line).
- Interatomic vectors: for every pair of atoms (all symmetry images) the vector is drawn as a ring when it lies within 0.4 Å of the section; ring size ~ Z·Z. Purple = atom with its own symmetry image (these sit on the Harker elements), blue-green = other vectors, dashed = involves an atom that is not in the model. *Min. weight* hides weak vectors; the atom pairs can be limited to the model or to vectors with a missing atom. Hovering a ring shows the atom pair.

## Resolution limit

The resolution sliders (Map card of both tabs) start at the d<sub>min</sub> of the data: the left end means all reflections ("all data (d ≥ 0.80 Å)"), moving to the right cuts reflections with a smaller d-spacing. The slider can only make the resolution worse, never better than the data, and every position has an effect.

## Touch / tablet

On touch and pen input a small bar appears at the bottom (also with `?touch=1`; `?touch=0` hides it). It replaces the modifier keys: *Pan* (drag pans, tap adds a model atom), *Turn* (drag turns the section, tap picks atoms; Fourier tab only), *Profile* (drag from atom to atom draws the line, tap removes a model atom). Two fingers always pinch-zoom and pan. A tap shows the read-out at that point and stays until the next tap; tapping a control with a hint shows the hint. *Reset view* is the double-click. The bar can be moved with the grip on its left edge (the position is remembered in this browser); a double-tap on the grip puts it back at the bottom. Mouse and keyboard work exactly as before.

## Full screen

The button at the top right of a map (Fourier and Patterson tab) lets the map fill the whole browser window (not the browser's own full-screen mode, so it works the same on desktop and tablet). The sidebar and the log are hidden; the section, zoom, tilt and profile line stay as they are, and clicking, panning and the simulated refinement keep working. A profile line is shown as an overlay in the lower left corner of the map; *Hide profile* at the top right switches it off. **Esc** or the button at the top right goes back. On touch input the button is in the touch bar (*Full screen*), the mode bar stays available, and the exit button is at the top right.
