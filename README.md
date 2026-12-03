# EvDock

Arrange protein chains and ligands, sketch molecules, and inspect interfaces in one responsive 3D view. Editing and calculations run in your browser.

## Try it

Load `7AMA` to get two protein chains and a ligand. In **Move**, drag a chain and watch its contacts change. In **Edit**, draw with the pencil or erase with the eraser.

## Controls

| Action | How |
| --- | --- |
| Load structures | Enter a PDB ID, protein or molecule name, PubChem CID, or SMILES and click **Load**. Upload or drop PDB, mmCIF, SDF, or MOL files. |
| Rotate / translate | Drag a structure to rotate it. Right drag or Shift-drag to translate it. Drag empty canvas to rotate the view; right drag or Shift-drag to pan. Scroll to zoom. |
| Erase | Choose the eraser. Hover an atom or bond to preview it in gold; click to erase it. Erasing can split a molecule into separate pieces. |
| Draw | Choose the pencil. Click empty canvas to start a molecule; click an atom to grow it. Drag between atoms to make a bond, close a ring, or join molecules. |
| Bond order | With the pencil, click a bond to cycle through single, double, and triple. Ring double bonds rearrange automatically when a valid Kekulé pattern satisfies the requested order. |
| Add rings | Choose a ring pictogram, then click an atom to attach it, a bond to fuse it, or empty canvas to place it separately. The existing bond and atoms stay fixed during fusion. |
| Add groups | Open the functional group pictogram menu for carboxyl, methoxy, acetyl, carboxamide, or trifluoromethyl. Click a ligand atom to attach the group. |
| Inspect / refine | Contacts and clashes update as structures move. Turn on distances or use **Optimize** on an interface for local refinement. Protein pairs also show estimated PRODIGY ΔG and buried surface area. |

Added atoms use ideal bond geometry and nearby pocket sterics. Joining molecules moves the second molecule as a rigid unit. Scores and refinements are local estimates. Rename, show/hide, delete, undo/redo, Fit view, Save SDF, and Export PDB are in the left pane.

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

## Shortcuts

| Keys | Action |
| --- | --- |
| Enter in Load field | Load the query |
| Ctrl/⌘ Z | Undo |
| Ctrl/⌘ Y or Ctrl/⌘ Shift Z | Redo |
| Home or Ctrl/⌘ Home in viewer | Fit view |
| Escape | Leave Edit |

Text fields keep their normal editing shortcuts.
