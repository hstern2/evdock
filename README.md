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

1. Fetch a four-character PDB ID from RCSB, or upload PDB, mmCIF, or SDF files. Fetching falls back to mmCIF when a PDB file is unavailable. Upload one molecule per SDF file; its explicit bonds are kept in the viewer.
2. Check one or more chains or ligands, or click an object in the viewer to toggle its checkbox. One move/rotate handle appears at their combined atom centroid. The trash button beside each group removes it; Undo restores it.
3. Drag the handle center to move the checked groups together; drag its ring to rotate them as one rigid set. Drag empty space to orbit the view. Hovering over a structure highlights its group row.
4. Contact marks and counts update while groups move; turn on Show distances to label contact lines and clash X markers in Å. Buried area and ΔG refresh when the drag ends. Use Cleanup clashes for a restrained rigid-body pass, Undo/Redo for transforms, Fit view to reframe, and Export PDB to save the arranged structure.

The interface readout counts residue pairs with heavy atoms within 5.5 Å and severe heavy-atom overlaps. Protein–protein pairs also show approximate buried solvent-accessible area; it is omitted for pairs involving a ligand. Area uses 32 surface samples per atom, a 1.4 Å solvent probe, and simple element radii; it is a quick estimate, not a FreeSASA result. Residue sticks keep the object's trace color for carbon and use CPK element colors at heteroatoms. The contact legend stays visible while contact marks appear and disappear. Contact marks identify hydrophobic, polar, hydrogen-bond, salt-bridge, π-stacking, cation–π, metal-coordination, and clash geometry. Untyped close contacts remain in the count but have no mark. Aromatic rings are identified once when a structure loads; contact geometry is checked in the browser worker as groups move. The geometric cutoffs are informed by [PLIP's documentation](https://github.com/pharmai/plip/blob/master/DOCUMENTATION.md), but this is a lightweight classifier, not a PLIP run. Hydrogen-bond and salt-bridge marks are candidates because protonation and complete interaction geometry are not evaluated.

For protein–protein pairs, the app evaluates the [published PRODIGY contact/NIS model](https://github.com/haddocking/prodigy) in JavaScript. Its residue contact classes and coefficients match the reference model, but solvent accessibility is approximated with 32 samples instead of FreeSASA. The displayed ΔG is therefore an estimate, not an exact PRODIGY result. It is omitted for protein–ligand pairs. Highly clashed poses can produce unreliable estimates. The 3BZD example gives approximately −9.4 kcal/mol, matching the reference output to one decimal place; that example is a check, not a general accuracy guarantee.

Cleanup translates all loaded groups, regardless of selection, without rotating them or changing internal geometry. It uses a quick local pass for modest clashes and a directional search with small sideways adjustments for deeply overlapping poses. A ligand with a clean protein interface moves with that protein while the other clashes are resolved. The result is then pulled back toward the starting pose while remaining clash-free when possible. Some strongly rotated or interlocked poses can still lose contacts or retain clashes; Cleanup does not optimize binding energy. Linker building and detailed molecular mechanics are future steps.
