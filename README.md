# EvDock

Lightweight Streamlit workspace for arranging protein chains and bound ligands into a ternary-complex sketch. NGL renders and transforms structures in the local browser; moving groups does not trigger Python reruns.

## Run over SSH

On the Oracle instance:

```bash
cd /home/ubuntu/evdock
uv venv .venv
uv pip install --python .venv/bin/python -r requirements.txt
npm install
npm run build
.venv/bin/streamlit run app.py --server.address 127.0.0.1 --server.port 8501
```

On your laptop:

```bash
ssh -L 8501:127.0.0.1:8501 ubuntu@YOUR_ORACLE_HOST
```

Open `http://localhost:8501` on your laptop.

## Current workflow

1. Use the single Fetch field for a PDB ID, protein name, molecule name, PubChem CID, or SMILES. PDB IDs load directly; protein names show five RCSB matches; molecules load as 3D SDF from [PubChem PUG REST](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest). Local molecule suggestions come from the `~/amsr` [DrugCentral-derived list](https://drugcentral.org/download). You can also upload or drop PDB, mmCIF, SDF, or MOL files. Fetching a PDB ID falls back to mmCIF when a PDB file is unavailable. Upload one molecule per SDF file; its explicit bonds are kept in the viewer.
2. **Move** is the default tool. Left or middle drag a structure to rotate it around its center; right drag or Shift + left drag translates it. Dragging empty space moves the view. Scroll to zoom.
3. **Edit** lets you click empty space to start a molecule, click any ligand atom to grow it, or drag from one atom to another to make a bond. Dragging between molecules joins them into one ligand with the second molecule placed at ideal bond geometry; dragging within a molecule closes a ring. Ring templates can also be placed on empty canvas. Click a bond to cycle its valid single, double, and triple orders. The ring icon beside Erase atom shifts alternating double bonds to another valid Kekulé pattern when one exists; it is undoable. Middle drag rotates the view and right drag translates it while editing. OH, NH₂, C=O, COOH, phenyl, cyclohexyl, pyridine, pyrimidine, imidazole, and furan attach in one action. Ring buttons show molecular pictograms; hover for names. The browser worker sets bond lengths and angles and checks nearby pocket atoms in 3D. Newly added atoms and groups are placed by geometry and sterics, with the surrounding structures fixed. The Name field renames the ligand; Erase atom removes any atom and separates disconnected pieces into molecules; Save SDF preserves bond orders. The Move button or Escape exits Edit. Double click a ligand or empty space to enter Edit directly.
4. Hovering over a structure highlights its row. The pencil icon renames it, the eye icon hides or shows it, and the trash icon deletes it. Changes are undoable.
5. Contact marks and counts update while groups move; turn on Show distances to label contact lines and clash X markers in Å. Buried area and ΔG refresh when the drag ends. Interfaces lists protein pairs; Ligand contacts lists pairs involving a ligand. Each visible pair has its own Optimize button. Undo/Redo, Fit view, and Export PDB are in the left pane.

Hidden groups are omitted from interface scoring and Fit view, but remain in Export PDB.

With a mouse, the cursor follows the current action: grab for rotation, move for Shift/right-button translation, crosshair for drawing, a plus cursor over editable atoms, and a hand over editable bonds. On narrow screens, the controls stack above the viewer. Touch input has no hover cursor; its gesture design is still separate from the mouse workflow.

## Keyboard shortcuts

| Keys | Action | Where |
| --- | --- | --- |
| Enter | Fetch the typed structure or molecule | Fetch field |
| Ctrl/⌘ Z | Undo | App, except text fields |
| Ctrl/⌘ Y or Ctrl/⌘ Shift Z | Redo | App, except text fields |
| Home or Ctrl/⌘ Home | Fit all loaded groups | Focused viewer |
| Escape | Leave Draw or Edit mode | App |

Click the viewer to focus it. Text fields keep their normal editing shortcuts. NGL's default `i`, `k`, `p`, and `r` actions are disabled.

The contact readout counts residue pairs with heavy atoms within 5.5 Å and severe heavy-atom overlaps. Protein–protein pairs also show approximate buried solvent-accessible area; it is omitted for pairs involving a ligand. Area uses 32 surface samples per atom, a 1.4 Å solvent probe, and simple element radii; it is a quick estimate, not a FreeSASA result. Residue sticks keep the object's trace color for carbon and use CPK element colors at heteroatoms. The contact legend stays visible while contact marks appear and disappear. Contact marks identify hydrophobic, polar, hydrogen-bond, salt-bridge, π-stacking, cation–π, metal-coordination, and clash geometry. Untyped close contacts remain in the count but have no mark. Aromatic rings are identified once when a structure loads; contact geometry is checked in the browser worker as groups move. The geometric cutoffs are informed by [PLIP's documentation](https://github.com/pharmai/plip/blob/master/DOCUMENTATION.md), but this is a lightweight classifier, not a PLIP run. Hydrogen-bond and salt-bridge marks are candidates because protonation and complete interaction geometry are not evaluated.

For protein–protein pairs, the app evaluates the [published PRODIGY contact/NIS model](https://github.com/haddocking/prodigy) in JavaScript. Its residue contact classes and coefficients match the reference model, but solvent accessibility is approximated with 32 samples instead of FreeSASA. The displayed ΔG is therefore an estimate, not an exact PRODIGY result. It is omitted for protein–ligand pairs. Highly clashed poses can produce unreliable estimates. The 3BZD example gives approximately −9.4 kcal/mol, matching the reference output to one decimal place; that example is a check, not a general accuracy guarantee.

Each protein-pair Optimize action holds the first protein fixed and translates and rotates the second as a rigid body. A ligand cleanly bound to the second protein moves with it. The browser worker searches farther when a pose is clashed and performs several local refinement passes in the same action. The result is one undoable change. A ligand-pair Optimize action moves only that ligand's atoms against the clicked partner, keeping other groups fixed. Bonded distances, angles, ring geometry, and stereochemistry are restrained. If atom relaxation leaves clashes, the worker tries nearby rigid ligand shifts while preserving those constraints. Both optimizers are local pose refinements, not full force fields or global docking searches; contact counts may fall when a deeply overlapping pose is separated, and a search may still leave clashes. Linker building and detailed molecular mechanics are future steps.
