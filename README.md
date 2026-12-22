# EvDock

Arrange protein chains and ligands, sketch molecules, and inspect interfaces in one responsive 3D view. Editing and calculations run in your browser.

## Try it

Load `7AMA` to get two protein chains and a ligand. Drag a chain and watch its contacts change. Use the atom, ring, and eraser tools to edit ligands.

## Controls

| Action | How |
| --- | --- |
| Load structures | Enter a PDB ID, protein or molecule name, PubChem CID, or SMILES and press Enter. A four-character query is tried as a PDB ID first, then as a molecule. |
| Open a file | Use the upload icon in the tool row for a PDB, CIF, mmCIF, or SDF file. Loading returns to Move. |
| Export PDB | Use the download icon beside Upload to save all visible objects at their current positions as one PDB. |
| Select / move | Click a protein or a name in the left list to select that whole object; click a ligand atom to select just that atom. Shift-click adds or removes. Left drag rotates; right, Ctrl, or Shift drag translates. Click empty canvas to clear. |
| Move part of a ligand | Select atoms (click, Lasso or Box), then drag one of them. Only the selected atoms move, rigidly; on release they stay put and the rest of the molecule relaxes around them. Undo reverts the whole move. Dragging an unselected atom moves the whole molecule. |
| Lasso selection | Choose Lasso, then drag a loop. Ligand atoms inside it are selected; if there are none, whole proteins are. Shift adds. Move returns when you release. |
| Box selection | Same as Lasso, with a rectangle. |
| Delete selection | Press Delete or Backspace (the Mac delete key) to remove selected objects or ligand atoms. Deleting atoms can split a molecule. Undo restores it. |
| Move the view | Drag empty canvas with the same controls. Scroll to zoom. |
| Protein surface | Each protein displays a transparent surface, built once in a browser worker. |
| Change an atom | Choose C, N, O, S, F, Cl, Br, P, or I; click an atom to change it. Click empty canvas to start a molecule with that atom. |
| Bond tool | Click a bond to cycle through allowed orders or an atom to add carbon. Click or drag in empty canvas to place ethane. |
| Draw or connect | Drag from an atom into empty space to add the chosen atom or ring. Drag to another atom to bond, close a ring, or join molecules. |
| Add rings | Choose a ring pictogram; drag from an atom to attach it, click a bond to fuse it, or click empty canvas to place it separately. |
| Add PEG | Choose PEG and draw a freehand path from an atom or empty space. The live preview counts units along the path. Release on another ligand atom to connect them. Click empty space for one unit. |
| Erase | Choose the eraser; click a highlighted atom or bond to remove it. This can split a molecule into separate pieces. |
| Export molecule | Click the export icon beside a molecule to download its current structure as SDF. |
| Molecule info | Click ⓘ beside a ligand for immediate formula, average MW, atom counts, and formal charge where the graph supports them. PubChem properties and a Wikipedia link appear when available. Drawn molecules acquire matching PubChem names after a short pause; manual renames stay fixed. |
| Inspect / refine | Contacts and clashes update as structures move. Ligand counts and **Optimize** appear in the object list. The lower list shows only protein pairs, with **Optimize**, estimated PRODIGY ΔG, and buried surface area. Hover a protein pair in either the list or the 3D contact display to highlight it in both places. |

New atoms, changed atoms, rings, and groups relax bond lengths, angles, and local sterics as they are drawn. Flat aromatic rings and sp² centers stay planar; curved carbon cages keep their shape. Ligand **Optimize** is a quick local cleanup, not a careful force field: it uses an implicit-hydrogen model, adds no torsion terms beyond ring planarity and E/Z, and one click reaches a local minimum (a second click changes nothing). Alone, a ligand is relaxed with a port of the AMSR geometry restraints. Near other objects, it is refined in place against them. Tetrahedral carbon handedness is remembered from load or drawing and restored, and distorted fullerene cages are repaired. Protein **Optimize** moves chains as rigid bodies with a progress bar. Joining molecules moves the second molecule as a rigid unit. Scores and refinements are local estimates. PDB ligands show their source, residue code, chain, and residue number; drawn molecules start as molecule 1, molecule 2, etc., then acquire a PubChem name when matched. Deleted molecule numbers are reused. Double-click a name to rename it. Show/hide, delete, undo/redo, and Fit view are in the left pane.

Contact counts include every typed interaction site. To keep the view readable, each residue or ligand atom draws only its strongest contact (metal, salt bridge, π, H-bond, polar, then hydrophobic; shorter wins ties), and hydrophobic lines are dropped where a more specific interaction already exists. Hover a protein pair or a ligand to draw all of its lines. Counts and the PRODIGY estimate always use every contact. Clash counts group overlaps at a site; dense clashes show representative X marks. The legend uses the same colors and dash or dot patterns as the interface marks; solid sticks show residues. H-bond marks are candidates based on compatible donor and acceptor roles and a 2.4–3.5 Å heavy-atom distance (after clash, metal and salt-bridge checks). Standard amino-acid atom names supply conventional roles. SDF ligands use their retained bond orders and formal charges for simple oxygen, amine, amide, imine and nitrile chemistry. Other ligand chemistry is left polar unless an explicit attached hydrogen supports donation. Histidine ring nitrogens require an explicit hydrogen for donation and are not assigned acceptor roles. Neutral standalone oxygen from an SDF is treated as water-like; PDB waters are normally excluded on import. Explicit donor hydrogens, including deuterium, must satisfy an H···acceptor distance of at most 2.6 Å and a donor–H···acceptor angle of at least 120°. Missing hydrogens allow compatible distance-only candidates. Aromatic and conjugated nitrogen assignments are deliberately limited to clearly supported roles. Protonation, tautomerism, modified residues, sulfur roles, acceptor directionality and incomplete ligand graphs are not fully modeled. These marks do not establish hydrogen bonding or binding energy.

For a reproducible local contact-analysis benchmark, run `node benchmarks/contact-analysis.mjs`. It measures fast worker setup separately from changed-transform scores for two synthetic protein surfaces and a protein surface with the existing tadalafil SDF fixture. It excludes browser scheduling, message transfer, rendering and the full post-drag surface-area calculation.

## Run on Linux

Install Git, Python 3 with `venv`, Node.js 18+ and npm. On Ubuntu or Debian:

```bash
sudo apt update
sudo apt install -y git python3 python3-venv python3-pip nodejs npm
```

If `node --version` is below 18, install a newer Node.js release. Then:

```bash
git clone https://github.com/OrogenTX/evdock.git
cd evdock
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
npm ci
npm run build
.venv/bin/streamlit run app.py
```

Open the URL printed by Streamlit. Run `npm run build` again after changing the JavaScript.

## Deploy (appserver)

EvDock runs as the `evdock` systemd service on `appserver`, bound to localhost:8501. To view it: `ssh -L 8501:localhost:8501 appserver`, then open http://localhost:8501.

- First time, on the server: `deploy/setup.sh`
- After changes, from your laptop: `deploy/push.sh` (pushes, then pulls, rebuilds and restarts on the server)

## Develop and test

```bash
npm test                          # unit and worker tests
npm run build && npm run smoke    # headless-Chrome check (set CHROME if not found)
```

Requires a WebGL browser with module workers (Chrome 80+, Firefox 114+, Safari 15.4+), on a laptop or desktop.

## Shortcuts

| Keys | Action |
| --- | --- |
| Enter in Load field | Load the query |
| M | Move |
| L | Lasso |
| B | Bond |
| E | Eraser |
| C, N, O, S, F, P, I | Choose that atom tool (Cl and Br: click only) |
| Delete or Backspace | Delete the selection |
| Ctrl/⌘ Z | Undo |
| Ctrl/⌘ Y or Ctrl/⌘ Shift Z | Redo |
| Home or Ctrl/⌘ Home in viewer | Fit view |
| Escape | Return to Move; clear an atom selection |

Text fields keep their normal editing shortcuts.
