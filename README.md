# EvDock

Fast, browser-side 3D editor for protein complexes and ligands. Streamlit serves the app; viewing, editing, contacts, and local optimization run in JavaScript.

## Run on Linux

Install Git, Python 3 with `venv`, Node.js 18+ and npm. On Ubuntu or Debian:

```bash
sudo apt update
sudo apt install -y git python3 python3-venv python3-pip nodejs npm
```

If `node --version` reports less than 18, install a newer Node.js release. Then:

```bash
git clone https://github.com/OrogenTX/evdock.git
cd evdock
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
npm ci
npm run build
.venv/bin/streamlit run app.py
```

Open the URL printed by Streamlit. Rebuild with `npm run build` after changing the JavaScript.

## Use

- **Load:** Fetch a PDB ID, protein or molecule name, PubChem CID, or SMILES. Upload or drop PDB, mmCIF, SDF, or MOL files.
- **Move:** Drag a structure to rotate it; right drag or Shift-drag to translate it. Drag empty canvas to rotate the view; right drag or Shift-drag to pan. Scroll to zoom. Double click a ligand or empty canvas to enter Edit.
- **Edit:** Click empty canvas to start a molecule. Click an atom to grow it; drag from an atom to guide growth. Drag between atoms to close a ring or join two molecules. Click a bond to cycle valid single, double, and triple orders.
- **Templates:** Add OH, NH₂, C=O, COOH, phenyl, cyclohexyl, pyridine, pyrimidine, imidazole, or furan. Click empty canvas to place a ring. The ring-bond icon switches to another valid Kekulé pattern when available.
- **Erase:** Remove any ligand atom. Disconnected pieces become separate molecules. Rename, hide, delete, and undo changes from the left pane. Save an edited ligand as SDF or export the scene as PDB.
- **Interfaces:** Contact lines, clash marks, and optional distances update as structures move. Protein pairs show estimated PRODIGY ΔG and buried surface area. Each interface has a local **Optimize** action.

Atoms and groups attached to a ligand use ideal bond geometry and nearby pocket sterics, with other structures fixed. Joining molecules moves the second molecule as a rigid unit. Interface and geometry calculations approximate local interactions.

## Shortcuts

| Keys | Action |
| --- | --- |
| Enter in Fetch | Load the query |
| Ctrl/⌘ Z | Undo |
| Ctrl/⌘ Y or Ctrl/⌘ Shift Z | Redo |
| Home or Ctrl/⌘ Home in viewer | Fit view |
| Escape | Leave Edit |

Text fields keep their normal editing shortcuts.
