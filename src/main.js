import * as NGL from 'ngl';
import { Vector3, Quaternion, CylinderGeometry, SphereGeometry, MeshBasicMaterial, InstancedMesh, Matrix4, Color,
  DynamicDrawUsage, InstancedBufferAttribute } from 'three';
import { LineSegments2 } from 'three/addons/lines/LineSegments2.js';
import { LineSegmentsGeometry } from 'three/addons/lines/LineSegmentsGeometry.js';
import { LineMaterial } from 'three/addons/lines/LineMaterial.js';
import { canChangeAtom, canCloseRing, canGrow, nextAllowedBondOrder, ligandSdf, removeAtomComponents, removeAtomsComponents, removeBondComponents } from './ligand-edit.js';
import { captureStereo } from './ligand-forcefield.js';
import { pegFragment, pegUnitsForDistance, ringTemplates } from './ligand-fragments.js';
import { isGroupHovered, nextSelection, nextMoleculeName } from './group-interaction.js';
import { pointInPolygon } from './lasso.js';
import { parsePdb } from './pdb.js';
import { scenePdb } from './pdb-export.js';
import { isReadableName, localMoleculeInfo, lookupMolecule, moleculeKey } from './molecule-info.js';
import { contactColors, contactStyles } from './contact-styles.js';
import { patchContactShader } from './contact-lines.js';
import moleculeNamesText from './molecule-names.txt?raw';
import './style.css';

const atomTools = ['C', 'N', 'O', 'S', 'F', 'CL', 'BR', 'P', 'I'];
const ringLabels = { phenyl: 'Phenyl', cyclopentyl: 'Cyclopentane', cyclohexyl: 'Cyclohexane',
  pyridine: 'Pyridine', pyrimidine: 'Pyrimidine', imidazole: 'Imidazole', furan: 'Furan',
  thiophene: 'Thiophene', piperidine: 'Piperidine', morpholine: 'Morpholine' };
const optimizeIcon = '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="m4 20 10.5-10.5"/><path d="m13 8 3 3"/><path d="M18 3v4M16 5h4M20 12v3M18.5 13.5h3M8 3v3M6.5 4.5h3"/></svg>';
const contactLegend = Object.entries(contactStyles).map(([kind, style]) => {
  const { on, period, width } = style.mark;
  return `<span title="${kind === 'hbond' ? 'Inferred from donor/acceptor roles and distance; uses hydrogen positions when present' : kind === 'salt' ? 'Distance-based candidate' : style.label}"><svg viewBox="0 0 36 12" aria-hidden="true" stroke="${style.color}"><line x1="3" x2="33" y1="6" y2="6" stroke-width="${width}" stroke-dasharray="${on || 0.01} ${period - (on || 0.01)}"/></svg>${style.label}</span>`;
}).join('');

document.getElementById('app').innerHTML = [
  '<div class="shell"><aside>',
  '<h1>EvDock</h1>',
  '<section>',
  '<input id="fetch-input" name="structure-query" autocomplete="off" autocorrect="off" autocapitalize="off" spellcheck="false" aria-label="Enter protein or molecule name, ID, or SMILES" title="PDB ID, protein or molecule name, PubChem CID, or SMILES · Enter to load" placeholder="enter protein or molecule name, ID, or SMILES"><input id="upload-input" type="file" accept=".pdb,.cif,.mmcif,.sdf" hidden>',
  '<div id="search-results" hidden></div>',
  '<div id="status" role="status"></div><div id="groups"></div></section>',
  '<section class="toolbar" role="toolbar" aria-label="Viewer tools"><button id="move-mode" class="active" aria-pressed="true" title="Move · Drag to rotate, right-drag to translate" aria-label="Move"><svg viewBox="0 0 24 24" aria-hidden="true"><ellipse cx="12" cy="12" rx="5.8" ry="2.5"/><ellipse cx="12" cy="12" rx="2.5" ry="5.8"/><path d="M12 5V2l-2 2m2-2 2 2M12 19v3l-2-2m2 2 2-2M5 12H2l2-2m-2 2 2 2M19 12h3l-2-2m2 2-2 2"/></svg></button><button id="lasso-mode" aria-pressed="false" title="Lasso · Drag around ligand atoms or objects to select; Shift adds" aria-label="Lasso" disabled><svg viewBox="0 0 24 24" aria-hidden="true"><path stroke-dasharray="2 2" d="M5 5c4-3 12-2 14 4 3 8-7 11-13 8C1 14 2 8 5 5Z"/><path d="m7 18 1 4 3-3"/></svg></button><button id="box-mode" aria-pressed="false" title="Box select · Drag a rectangle around ligand atoms or objects; Shift adds" aria-label="Box select" disabled><svg viewBox="0 0 24 24" aria-hidden="true"><rect x="4" y="5" width="16" height="14" rx="1" stroke-dasharray="2 2"/><path d="m16 21 2-2 2 2"/></svg></button><span class="separator" aria-hidden="true"></span><button id="erase-mode" title="Eraser · Click a highlighted atom or bond to remove it" aria-label="Eraser"><svg viewBox="0 0 24 24" aria-hidden="true"><path d="M9 3 2 13l8 8h7l5-7L12 3Z M6 17h14"/></svg></button><button id="undo" title="Undo · Ctrl/⌘ Z" aria-label="Undo" disabled><svg viewBox="0 0 24 24" aria-hidden="true"><path d="M9 7 4 12l5 5M4 12h10a6 6 0 0 1 6 6"/></svg></button><button id="redo" title="Redo · Ctrl/⌘ Y or Ctrl/⌘ Shift Z" aria-label="Redo" disabled><svg viewBox="0 0 24 24" aria-hidden="true"><path d="m15 7 5 5-5 5m5-5H10a6 6 0 0 0-6 6"/></svg></button><button id="fit" title="Fit view · Home or Ctrl/⌘ Home" aria-label="Fit view" disabled><svg viewBox="0 0 24 24" aria-hidden="true"><path d="M9 3H3v6m12-6h6v6M3 15v6h6m12-6v6h-6M3 3l6 6m12-6-6 6M3 21l6-6m12 6-6-6"/></svg></button><button id="upload" title="Upload PDB, CIF, or SDF" aria-label="Upload structure file"><svg viewBox="0 0 24 24" aria-hidden="true"><path d="M12 16V3m0 0L7 8m5-5 5 5M4 15v4a2 2 0 0 0 2 2h12a2 2 0 0 0 2-2v-4"/></svg></button><button id="export-pdb" title="Export visible objects as PDB" aria-label="Export visible objects as PDB" disabled><svg viewBox="0 0 24 24" aria-hidden="true"><path d="M12 3v13m0 0-5-5m5 5 5-5M4 15v4a2 2 0 0 0 2 2h12a2 2 0 0 0 2-2v-4"/></svg></button></section>',
  '<section class="edit-toolbar" role="toolbar" aria-label="Edit tools"><div class="element-tools">',
  '<button id="bond-tool" data-tool="bond" title="Bond · Click bond to cycle order; click atom to add carbon · Click or drag empty canvas to draw ethane" aria-label="Bond"><svg viewBox="0 0 28 28" aria-hidden="true"><path d="M5 19 23 9"/><circle cx="5" cy="19" r="1.5"/><circle cx="23" cy="9" r="1.5"/></svg></button>',
  ...atomTools.map(element => `<button data-element="${element}" title="Click atom to change; drag from atom to add; click canvas to place" aria-label="${element}"><span class="atom-${element.toLowerCase()}">${element[0] + element.slice(1).toLowerCase()}</span></button>`),
  '</div><div class="element-tools ring-tools">',
  ...Object.entries(ringLabels).map(([kind, label]) => `<button data-fragment="${kind}" data-kind="ring" title="${label} · Drag from atom to attach; click bond to fuse; click empty canvas to place">${label}</button>`),
  '<button id="peg-tool" data-fragment="peg" title="PEG linker · Drag freely from an atom or empty canvas; release on atom to connect · Click empty canvas for one unit" aria-label="PEG linker"><svg viewBox="0 0 28 28" aria-hidden="true"><path d="M7 19 10 12 17 17 20 10"/><text class="oxygen" x="4" y="20">O</text><text class="oxygen" x="24" y="9">O</text></svg></button>',
  '</div></section>',
  '<section id="interface-section" hidden aria-label="Protein interfaces"><h2>INTERFACES</h2><div id="interfaces"></div></section>',
  '<section id="contact-controls" hidden>',
  `<div class="legend">${contactLegend}<span class="clash">Clash</span></div>`,
  '<label class="distance-toggle"><input id="distances" type="checkbox"> Show distances</label></section>',
  '</aside><main><div id="viewport" tabindex="0" aria-label="Molecular viewer" title="Left or middle drag rotates · Right, Ctrl, or Shift drag translates · Wheel zooms"></div><div id="clash-markers"></div><div id="distance-labels"></div><div id="edit-preview"><div id="edit-atom-preview" hidden></div><div id="edit-bond-preview" hidden></div></div><div id="draw-preview" hidden></div><div id="lasso-layer" hidden><svg id="lasso-svg" aria-hidden="true" preserveAspectRatio="none"><path id="lasso-path"/></svg></div></main></div>'
].join('');

const $ = id => document.getElementById(id);
$('move-mode').title = 'Move · Click to select an object or ligand atom; Shift-click to add · Drag to rotate (a selected atom group moves alone and the rest relaxes); right, Ctrl, or Shift drag to translate';
const toolShortcuts = { m: '#move-mode', l: '#lasso-mode',
  b: '#bond-tool', e: '#erase-mode',
  ...Object.fromEntries(['C', 'N', 'O', 'S', 'F', 'P', 'I'].map(element =>
    [element.toLowerCase(), `[data-element="${element}"]`])) };
for (const [key, selector] of Object.entries(toolShortcuts)) {
  document.querySelector(selector).title += ` · ${key.toUpperCase()}`;
}
for (const button of document.querySelectorAll('[data-kind="ring"]')) {
  const ring = ringTemplates[button.dataset.fragment];
  if (!ring) continue;
  const { elements, doubles } = ring;
  const points = [...elements].map((_, i) => {
    const angle = -Math.PI / 2 + i * 2 * Math.PI / elements.length;
    return [14 + 10 * Math.cos(angle), 14 + 10 * Math.sin(angle)];
  });
  const outline = points.map(point => point.map(value => value.toFixed(1)).join(',')).join(' ');
  const inner = doubles.map(i => {
    const a = points[i], b = points[(i + 1) % points.length];
    const p = [a, b].map(([x, y]) => [x + (14 - x) * 0.24, y + (14 - y) * 0.24]);
    return `<path d="M${p[0][0].toFixed(1)} ${p[0][1].toFixed(1)}L${p[1][0].toFixed(1)} ${p[1][1].toFixed(1)}"/>`;
  }).join('');
  const labels = [...elements].map((element, i) => element === 'C' ? '' :
    `<text class="atom-${element.toLowerCase()}" x="${points[i][0].toFixed(1)}" y="${points[i][1].toFixed(1)}">${element}</text>`).join('');
  button.innerHTML = `<svg viewBox="0 0 28 28" aria-hidden="true"><polygon points="${outline}"/>${inner}${labels}</svg>`;
  button.setAttribute('aria-label', button.title);
}
const tooltip = document.createElement('div');
tooltip.id = 'tooltip';
tooltip.setAttribute('role', 'tooltip');
tooltip.hidden = true;
document.body.append(tooltip);
let tooltipTarget = null, tooltipTimer = 0, tooltipX = 0, tooltipY = 0;
function hideTooltip() {
  clearTimeout(tooltipTimer);
  tooltipTimer = 0;
  tooltipTarget = null;
  tooltip.hidden = true;
}
function tooltipElement(element) {
  const target = element instanceof Element ? element.closest('[title], [data-tooltip]') : null;
  if (!target) return null;
  const title = target.getAttribute('title');
  if (title) { target.dataset.tooltip = title; target.removeAttribute('title'); }
  return target.dataset.tooltip ? target : null;
}
function showTooltip() {
  if (!tooltipTarget?.isConnected) return;
  tooltip.textContent = tooltipTarget.dataset.tooltip;
  tooltip.hidden = false;
  const bounds = tooltipTarget.getBoundingClientRect();
  const canvas = tooltipTarget.id === 'viewport';
  const width = tooltip.offsetWidth, height = tooltip.offsetHeight;
  const x = canvas ? tooltipX + 13 : bounds.left + bounds.width / 2 - width / 2;
  const y = canvas ? tooltipY + 16 : bounds.bottom + 6;
  tooltip.style.left = `${Math.max(6, Math.min(innerWidth - width - 6, x))}px`;
  tooltip.style.top = `${y + height > innerHeight - 6 ?
    (canvas ? tooltipY : bounds.top) - height - 7 : y}px`;
}
document.addEventListener('pointerover', event => {
  if (event.pointerType === 'touch') return;
  const target = tooltipElement(event.target);
  if (target === tooltipTarget) return;
  hideTooltip();
  if (!target) return;
  tooltipTarget = target;
  tooltipX = event.clientX;
  tooltipY = event.clientY;
  tooltipTimer = setTimeout(showTooltip, 450);
});
document.addEventListener('pointermove', event => {
  tooltipX = event.clientX;
  tooltipY = event.clientY;
  if (tooltipTarget?.id === 'viewport') {
    if (!tooltip.hidden) hideTooltip();
    if (!tooltipTimer) {
      tooltipTarget = tooltipElement(event.target);
      if (tooltipTarget) tooltipTimer = setTimeout(showTooltip, 450);
    }
  }
}, { passive: true });
document.addEventListener('pointerout', event => {
  if (tooltipTarget && !tooltipTarget.contains(event.relatedTarget)) hideTooltip();
});
document.addEventListener('pointerdown', hideTooltip);
document.addEventListener('wheel', hideTooltip, { passive: true });
document.addEventListener('scroll', hideTooltip, true);
document.addEventListener('keydown', hideTooltip);
const stage = new NGL.Stage('viewport', { backgroundColor: 'white', quality: 'medium', sampleLevel: -1,
  lightIntensity: 1.7, ambientIntensity: 0.18, tooltip: false });
const canvas = stage.viewer.renderer.domElement;
// Rotation taking screen axes to the scene's local axes, for converting pointer motion to scene motion.
const viewOrientation = (controls = stage.viewerControls) =>
  controls.rotation.clone().invert().multiply(stage.viewer.camera.getWorldQuaternion(new Quaternion()));
const groupAtPick = pick => groups.find(item => item.component === pick?.component);
stage.keyControls.clear();
stage.setParameters({ cameraType: 'perspective', clipNear: 0, clipDist: 0.1 });
stage.viewer.renderer.setClearColor(0xffffff, 1);
stage.mouseControls.remove('clickPick-*');
stage.mouseControls.remove('hoverPick');
stage.mouseControls.remove('drag-ctrl-shift-left');
stage.mouseControls.remove('drag-ctrl-shift-right');
stage.mouseControls.remove('drag-ctrl-left');
stage.mouseControls.remove('drag-shift-left');
stage.mouseControls.remove('drag-right');
stage.mouseControls.remove('drag-middle');
let suppressEditClick = false;
canvas.addEventListener('click', event => {
  if (suppressEditClick) { suppressEditClick = false; return; }
  if (event.button !== 0 || event.detail !== 1 || gesture || loadCount || optimizationPending ||
      !editGroup && !drawMode) return;
  const rect = canvas.getBoundingClientRect();
  const x = event.clientX - rect.left, y = rect.bottom - event.clientY;
  const pick = stage.pickingControls.pick(x, y);
  const target = editTarget(pick, x, y);
  const group = groupAtPick(pick) || target?.group;
  if (group?.type !== 'ligand') {
    if (editTool !== 'erase' && (editTool !== 'peg' || !group)) placeStandalone(x, y);
    return;
  }
  if (group !== editGroup) {
    editGroup = group;
    drawMode = false;
    showEditPreview(null);
    renderGroups();
  }
  if (editTool === 'erase') {
    if (target?.kind === 'atom') void eraseLigandAtom(group, target.index);
    else if (target?.kind === 'bond') void eraseLigandBond(group, target.a, target.b);
  } else if (target?.kind === 'bond') {
    if (ringTemplates[editTool]) addFragment(group, target.a, null, target.b);
    else if (editTool === 'bond') void setLigandBondOrder(group, target.a, target.b);
  } else if (target?.kind === 'atom') {
    if (editTool === 'bond') growLigandAtom(group, target.index, null, 'C');
    else if (atomTools.includes(editTool)) void changeLigandAtom(group, target.index, editTool);
  }
});
canvas.addEventListener('dblclick', event => {
  if (event.button !== 0 || editGroup || drawMode) return;
  if (loadCount || optimizationPending || gesture) return;
  const rect = canvas.getBoundingClientRect();
  const x = event.clientX - rect.left, y = rect.bottom - event.clientY;
  const pick = stage.pickingControls.pick(x, y);
  const group = groupAtPick(pick);
  if (group?.type === 'ligand') startEditing(group);
  else if (!group) startDrawing();
});
stage.mouseControls.remove('drag-left');
stage.mouseControls.add('drag-left', (viewer, dx, dy) => {
  if (!editGroup && !drawMode && !objectDragCandidate && !gesture) viewer.trackballControls.rotate(dx, dy);
});
stage.mouseControls.add('drag-middle', (viewer, dx, dy) => {
  if (!objectDragCandidate && !gesture) viewer.trackballControls.rotate(dx, dy);
});
stage.mouseControls.add('drag-right', (viewer, dx, dy) => {
  if (!objectDragCandidate && !gesture) viewer.trackballControls.pan(dx, dy);
});
stage.mouseControls.add('drag-shift-left', (viewer, dx, dy) => {
  if (!objectDragCandidate && !gesture) viewer.trackballControls.pan(dx, dy);
});
stage.mouseControls.add('drag-ctrl-left', (viewer, dx, dy) => {
  if (!objectDragCandidate && !gesture) viewer.trackballControls.pan(dx, dy);
});
canvas.addEventListener('contextmenu', event => event.preventDefault());

const groups = [];
function visibleGroups() { return groups.filter(group => !group.hidden); }
const analysis = new Worker(new URL('./analysis.worker.js', import.meta.url), { type: 'module' });
const liveAnalysis = new Worker(new URL('./analysis.worker.js', import.meta.url), { type: 'module' });
const DISTANCE_LIMIT = 64;
const CLASH_LIMIT = 48;
const STICK_LIMIT = 2000;
const contactCutoffs = { cationPi: 6.2, piStack: 5.8, hydrophobic: 4.3, hbond: 3.8,
  salt: 4.3, metal: 3.3, polar: 4.3 };
const contactGeometry = new LineSegmentsGeometry();
const contactMesh = new LineSegments2(contactGeometry,
  new LineMaterial({ vertexColors: true, transparent: true, opacity: 0.9, linewidth: 4,
    depthTest: true, depthWrite: false }));
let contactPositions = new Float32Array(0), contactColorData = new Float32Array(0);
let contactDashData = new Float32Array(0);
const contactPixelRatio = { value: 1 };
patchContactShader(contactMesh.material, contactPixelRatio);
// LineSegments2 sets the material's resolution (CSS pixels) itself; the mark shader also needs the pixel ratio.
function sizeContactPixels() {
  contactPixelRatio.value = stage.viewer.renderer.getPixelRatio();
}
function sizeContactGeometry(marks) {
  const needed = marks * 6;
  if (contactPositions.length < Math.max(needed, 6)) {
    const capacity = Math.max(needed, contactPositions.length * 2, 1536);
    contactGeometry.dispose();
    contactPositions = new Float32Array(capacity);
    contactColorData = new Float32Array(capacity);
    contactDashData = new Float32Array(capacity / 2);
    contactGeometry.setAttribute('instanceDash', new InstancedBufferAttribute(contactDashData, 3));
    contactGeometry.setPositions(contactPositions);
    contactGeometry.setColors(contactColorData);
    contactGeometry.attributes.instanceStart.data.setUsage(DynamicDrawUsage);
    contactGeometry.attributes.instanceColorStart.data.setUsage(DynamicDrawUsage);
  }
  contactGeometry.instanceCount = marks;
}
sizeContactGeometry(0);
contactMesh.frustumCulled = false;
sizeContactPixels();
stage.viewer.translationGroup.add(contactMesh);
let pegPreviewAtoms = new InstancedMesh(new SphereGeometry(0.2, 8, 6),
  new MeshBasicMaterial({ color: 0xffffff, transparent: true, opacity: 0.8, depthTest: false,
    depthWrite: false }), 32);
let pegPreviewBonds = new InstancedMesh(new CylinderGeometry(0.07, 0.07, 1, 6),
  new MeshBasicMaterial({ color: '#61707a', transparent: true, opacity: 0.75, depthTest: false,
    depthWrite: false }), 32);
pegPreviewAtoms.count = pegPreviewBonds.count = 0;
pegPreviewAtoms.frustumCulled = pegPreviewBonds.frustumCulled = false;
stage.viewer.translationGroup.add(pegPreviewBonds, pegPreviewAtoms);
const stickMesh = new InstancedMesh(new CylinderGeometry(0.10, 0.10, 1, 6),
  new MeshBasicMaterial({ transparent: true, opacity: 0.95, depthTest: true }), STICK_LIMIT);
stickMesh.count = 0;
stickMesh.frustumCulled = false;
stage.viewer.translationGroup.add(stickMesh);
const stickOwners = [];
const history = [];
// One muted hue per protein chain: a mid tone for the backbone trace, a deep one for stick carbons
// and a pale one for the surface.
const chainColors = [
  { trace: '#7f9db9', carbon: '#46627c', surface: '#a9c2d8' }, // slate blue
  { trace: '#c0a382', carbon: '#846444', surface: '#dbc5a6' }, // sand
  { trace: '#8dab94', carbon: '#506f5b', surface: '#b0ccb6' }, // sage
  { trace: '#a993b3', carbon: '#6e5779', surface: '#c8b5d1' }, // mauve
  { trace: '#bd9295', carbon: '#825458', surface: '#d9b7b9' }, // rose
  { trace: '#79aaaa', carbon: '#3f6d6e', surface: '#a6cccc' }  // teal
];
const selectionColor = '#b38a5c';
const selectedHoverColor = '#c3a274';
// Atom-level selection inside ligands (group -> Set of atom indices); exclusive with whole-object selection.
const ATOM_MARK_LIMIT = 1024;
const atomMarks = new InstancedMesh(new SphereGeometry(0.45, 12, 8),
  new MeshBasicMaterial({ color: selectionColor, transparent: true, opacity: 0.55, depthTest: false,
    depthWrite: false }), ATOM_MARK_LIMIT);
atomMarks.count = 0;
atomMarks.frustumCulled = false;
atomMarks.renderOrder = 4;
stage.viewer.translationGroup.add(atomMarks);
let atomSelection = new Map();
// NGL's picking pass draws everything in the scene; the translucent marks would hide the atoms under them.
const nglPick = stage.pickingControls.pick.bind(stage.pickingControls);
stage.pickingControls.pick = (x, y) => {
  atomMarks.visible = false;
  try { return nglPick(x, y); } finally { atomMarks.visible = true; }
};
const hoverColor = '#43b5cc';
const sulfurColor = '#8f8000';
const heteroColors = { N: '#3050f8', O: '#ff0d0d', S: sulfurColor, P: '#ff8000', F: '#90e050', CL: '#1ff01f', BR: '#a62929', I: '#940094', SE: '#ffa100' };
const elementScheme = NGL.ColormakerRegistry.getScheme({ scheme: 'element' });
const sulfurHex = new Color(sulfurColor).getHex();
const ligandColors = NGL.ColormakerRegistry.addScheme(function () {
  this.atomColor = atom => atom.element === 'S' ? sulfurHex : elementScheme.atomColor(atom);
});
const ligandHover = NGL.ColormakerRegistry.addScheme(function () {
  const carbon = new Color(hoverColor).getHex();
  this.atomColor = atom => atom.element === 'C' ? carbon : atom.element === 'S' ? sulfurHex : elementScheme.atomColor(atom);
});
const ligandSelected = NGL.ColormakerRegistry.addScheme(function () {
  const carbon = new Color(selectionColor).getHex();
  this.atomColor = atom => atom.element === 'C' ? carbon : atom.element === 'S' ? sulfurHex : elementScheme.atomColor(atom);
});
const ligandSelectedHover = NGL.ColormakerRegistry.addScheme(function () {
  const carbon = new Color(selectedHoverColor).getHex();
  this.atomColor = atom => atom.element === 'C' ? carbon : atom.element === 'S' ? sulfurHex : elementScheme.atomColor(atom);
});
let historyIndex = 0;
let sourceCount = 0;
let loadCount = 0;
let loadQueue = Promise.resolve();
let gesture = null;
const pointerState = { shift: false, ctrl: false, buttons: 0 };
const eraseCursor = `url("data:image/svg+xml,${encodeURIComponent('<svg xmlns="http://www.w3.org/2000/svg" width="24" height="24" viewBox="0 0 24 24"><path d="M9 3 2 13l8 8h7l5-7L12 3Z" fill="white" stroke="#27465c" stroke-width="2"/><path d="M6 17h14" stroke="#27465c" stroke-width="2"/></svg>')}") 2 22, crosshair`;
let objectDragCandidate = null;
let drawCandidate = null;
let hovered = null;
let hoveredPpi = null;
let hoveredPpiSource = null;
const ppiCards = new Map();
let selected = new Set();
let openInfoGroup = null;
const moleculeLookups = new Map();
let selectionMode = null;
let selectionStroke = null;
let suppressMoveClick = false;
let analysisRevision = 0;
let renderedRevision = 0;
let fullRevision = 0;
let analysisTimer = null;
const scoreInFlight = { fast: false, full: false };
const scorePending = { fast: null, full: null };
let groupId = 0;
let optimizationPending = false;
let optimizeProgress = 0;
let ligandOptimization = null;
let editGroup = null;
let drawMode = false;
let editPreview = null;
let editTool = 'C';
let pendingAtom = null;
let pendingChangedAtom = null;
let pendingRing = null;
let pendingBond = null;
let pendingFragment = null;
let pendingJoin = null;
let pendingPegBridge = null;
let pendingPlacedFragment = null;
let optimizingKey = null;
let displayedPairs = [];
let displayedTransforms = [];
let overlayLines = [];
let overlayClashes = [];
const distanceLabels = [];
const clashMarkers = [];

function ppiKey(a, b) { return [a, b].sort((x, y) => x - y).join('|'); }
function isHoveredGroup(group) {
  return isGroupHovered(group, hovered, hoveredPpi);
}
function setContactColor(line, color) {
  const { r, g, b } = color, offset = line.mark * 6;
  contactColorData[offset] = contactColorData[offset + 3] = r;
  contactColorData[offset + 1] = contactColorData[offset + 4] = g;
  contactColorData[offset + 2] = contactColorData[offset + 5] = b;
}
function updatePpiHoverStyles() {
  for (const [key, card] of ppiCards) {
    card.classList.toggle('hovered', hovered ?
      hovered.type === 'protein' && card.ppiGroups.includes(hovered) : hoveredPpi?.key === key);
  }
}
function hoverPpi(key, groupsForPair, source) {
  if (hoveredPpi?.key === key && hoveredPpiSource === source) return;
  const previous = hoveredPpi?.groups || [];
  hoveredPpi = key ? { key, groups: groupsForPair } : null;
  hoveredPpiSource = key ? source : null;
  for (const group of new Set([...previous, ...(groupsForPair || [])])) {
    colorGroup(group);
    group.row?.classList.toggle('hovered', !editGroup && !drawMode && isHoveredGroup(group));
  }
  updatePpiHoverStyles();
  refreshRevealedContacts();
}
function groupColor(group) {
  if (selected.has(group)) return isHoveredGroup(group) ? selectedHoverColor : selectionColor;
  return isHoveredGroup(group) && !editGroup && !drawMode ? hoverColor : group.baseColor;
}
function groupLabel(group) {
  if (group.type === 'ligand' || group.renamed) return group.name;
  return group.name === group.sourceName || group.sourceName.startsWith(group.name + ' ') ?
    group.sourceName : `${group.sourceName} · ${group.name}`;
}
function renameGroup(group, name) {
  name = name.trim();
  if (!name || name === group.name) return false;
  const before = group.name, beforeRenamed = !!group.renamed;
  group.name = name;
  group.renamed = true;
  recordAction({ type: 'rename', group, before, beforeRenamed, after: name });
  renderGroups();
  return true;
}

function moleculeLookup(group, graph, key) {
  const ccdId = key === group.ccdKey ? group.ccdId : null;
  const lookupKey = `${key}|${ccdId || ''}`;
  if (!moleculeLookups.has(lookupKey)) {
    const promise = lookupMolecule(graph, ccdId).catch(error => {
      moleculeLookups.delete(lookupKey);
      throw error;
    });
    moleculeLookups.set(lookupKey, promise);
    if (moleculeLookups.size > 40) moleculeLookups.delete(moleculeLookups.keys().next().value);
  }
  return moleculeLookups.get(lookupKey);
}

function scheduleMoleculeName(group) {
  if (!group.drawnNumber || group.renamed) return;
  const graph = ligandGraph(group), key = moleculeKey(graph);
  if (group.autoNameKey === key) return;
  group.autoNameKey = key;
  group.name = `molecule ${group.drawnNumber}`;
  clearTimeout(group.autoNameTimer);
  group.autoNameTimer = setTimeout(() => {
    if (!groups.includes(group) || group.renamed || group.autoNameKey !== key) return;
    moleculeLookup(group, graph, key).then(record => {
      if (!groups.includes(group) || group.renamed || group.autoNameKey !== key ||
          record.source !== 'Structure match' || !isReadableName(record.Title)) return;
      group.name = record.Title;
      renderGroups();
    }).catch(() => {});
  }, 800);
}

function renderMoleculeInfo(group, panel) {
  let graph;
  try { graph = ligandGraph(group); }
  catch (error) { panel.textContent = error.message; return; }
  const key = moleculeKey(graph);
  const local = localMoleculeInfo(graph, { inferHydrogens: group.sourceFormat === 'sdf' });
  const summary = document.createElement('div');
  const identity = document.createElement('div');
  identity.className = 'molecule-info-primary';
  identity.textContent = local.formula ?
    `${local.formula} · MW ${local.molecularWeight.toFixed(2)} g/mol` :
    `Elements ${local.composition}`;
  const counts = document.createElement('div');
  counts.textContent = `${local.heavyAtoms} heavy atoms · ${local.heteroAtoms} heteroatoms · charge ${local.charge > 0 ? '+' : ''}${local.charge}`;
  summary.append(identity, counts);
  summary.title = local.formula ? 'Formula and average molecular weight use normal implicit hydrogen valences' :
    `Explicit atoms: ${local.composition} · ${local.bonds} bonds`;
  const details = document.createElement('div');
  details.textContent = 'Looking up structure…';
  panel.replaceChildren(summary, details);
  moleculeLookup(group, graph, key).then(record => {
    if (!panel.isConnected || moleculeKey(ligandGraph(group)) !== key) return;
    details.replaceChildren();
    const line = document.createElement('div');
    line.textContent = record.CID ? `PubChem: ${record.Title || `CID ${record.CID}`} · CID ${record.CID}${record.source === 'Connectivity match' ? ' · connectivity only' : ''}` :
      'PubChem: no structure match · novelty undetermined';
    line.title = record.source;
    details.append(line);
    if (record.ccdName) {
      const reference = document.createElement('div');
      reference.textContent = `PDB ligand: ${record.ccdName}`;
      details.append(reference);
    }
    if (record.MolecularFormula) {
      const values = document.createElement('div');
      values.textContent = [record.MolecularFormula && record.MolecularFormula !== local.formula &&
        `PubChem formula ${record.MolecularFormula}`,
        record.MolecularWeight && (local.molecularWeight === null ||
          Math.abs(Number(record.MolecularWeight) - local.molecularWeight) > 0.1) &&
          `PubChem MW ${record.MolecularWeight} g/mol`,
        Number.isFinite(record.XLogP) && `XLogP ${record.XLogP}`,
        Number.isFinite(record.TPSA) && `TPSA ${record.TPSA} Å²`]
        .filter(Boolean).join(' · ');
      if (values.textContent) details.append(values);
    }
    const links = document.createElement('div');
    links.className = 'molecule-info-links';
    for (const [label, url] of [
      ['PubChem', record.CID && `https://pubchem.ncbi.nlm.nih.gov/compound/${record.CID}`],
      ['PDB ligand', record.ccdId && `https://www.rcsb.org/ligand/${record.ccdId}`],
      ['Wikipedia', record.wikipedia]
    ]) if (url) {
      const anchor = document.createElement('a');
      anchor.href = url;
      anchor.target = '_blank';
      anchor.rel = 'noopener noreferrer';
      anchor.textContent = label + ' ↗';
      links.append(anchor);
    }
    if (links.childNodes.length) details.append(links);
  }).catch(() => {
    if (panel.isConnected) details.textContent = 'Lookup unavailable. Close and reopen to retry.';
  });
}
function stickColor(group, element) {
  let color = heteroColors[element] || groupColor(group);
  if (color === group.baseColor) color = chainColors[group.paletteSlot].carbon;
  return new Color(color).convertLinearToSRGB();
}
function colorGroup(group) {
  if (!group?.representation) return;
  const hovered = isHoveredGroup(group) && !editGroup && !drawMode;
  const ligandScheme = selected.has(group) ?
    (hovered ? ligandSelectedHover : ligandSelected) : (hovered ? ligandHover : ligandColors);
  group.representation.setColor(group.type === 'ligand' ? ligandScheme : groupColor(group));
  let changed = false;
  for (let i = 0; i < stickOwners.length; i++) {
    const owner = stickOwners[i];
    if (owner.group === group && !heteroColors[owner.element]) {
      stickMesh.setColorAt(i, stickColor(group, owner.element));
      changed = true;
    }
  }
  if (changed && stickMesh.instanceColor) stickMesh.instanceColor.needsUpdate = true;
  stage.viewer.requestRender();
}
function updatePointerCursor() {
  if (gesture) { canvas.style.cursor = gesture.kind === 'move' ? 'move' : 'grabbing'; return; }
  if (drawCandidate) {
    canvas.style.cursor = drawCandidate.pegTarget || drawCandidate.endpoint?.valid ? 'pointer' :
      drawCandidate.endpoint ? 'not-allowed' : 'crosshair';
    return;
  }
  if (pointerState.shift || pointerState.ctrl || pointerState.buttons & 2) { canvas.style.cursor = 'move'; return; }
  if (pointerState.buttons & 4 || pointerState.buttons & 1 && !editGroup && !drawMode) {
    canvas.style.cursor = 'grabbing'; return;
  }
  if (editGroup || drawMode) {
    if (editTool === 'erase') { canvas.style.cursor = eraseCursor; return; }
    if (editPreview?.kind === 'bond') {
      canvas.style.cursor = ringTemplates[editTool] ? 'copy' : editTool === 'bond' ? 'pointer' : 'not-allowed';
      return;
    }
    canvas.style.cursor = editPreview?.kind === 'atom' ? 'pointer' : 'crosshair';
    return;
  }
  canvas.style.cursor = 'grab';
}
function hoverGroup(group) {
  if (hovered === group) return;
  const previous = hovered;
  hovered = group;
  if (!editGroup && !drawMode)
    for (const item of new Set([previous, group, ...(hoveredPpi?.groups || [])])) colorGroup(item);
  for (const item of groups) {
    item.row?.classList.toggle('hovered', !editGroup && !drawMode && isHoveredGroup(item));
  }
  updatePpiHoverStyles();
  updatePointerCursor();
  refreshRevealedContacts();
}
function updateAtomMarks() {
  for (const group of [...atomSelection.keys()]) if (!groups.includes(group)) atomSelection.delete(group);
  const point = new Vector3(), matrix = new Matrix4();
  let count = 0;
  for (const [group, indices] of atomSelection) {
    if (group.hidden) continue;
    for (const index of indices) {
      if (count >= ATOM_MARK_LIMIT || !group.atoms[index]) break;
      world(group, group.atoms[index], point);
      atomMarks.setMatrixAt(count++, matrix.makeTranslation(point.x, point.y, point.z));
    }
  }
  atomMarks.count = count;
  atomMarks.instanceMatrix.needsUpdate = true;
  stage.viewer.requestRender();
}
function selectAtoms(next) {
  selectGroups([]);
  atomSelection = new Map();
  for (const [group, indices] of next)
    if (groups.includes(group) && !group.hidden && group.type === 'ligand' && indices.size)
      atomSelection.set(group, new Set(indices));
  updateAtomMarks();
}
function atomAtPick(pick) {
  const group = groupAtPick(pick);
  if (!group || group.hidden || group.type !== 'ligand') return null;
  const index = Number.isInteger(pick.atom?.index) ? pick.atom.index : pick.closestBondAtom?.index;
  return Number.isInteger(index) && group.atoms[index] ? { group, index } : null;
}
function toggleAtom({ group, index }, additive) {
  const next = new Map(additive ? [...atomSelection].map(([g, set]) => [g, new Set(set)]) : []);
  const set = next.get(group) || new Set();
  if (additive && set.has(index)) set.delete(index); else set.add(index);
  next.set(group, set);
  selectAtoms(next);
}
function selectGroups(next) {
  if (atomSelection.size) { atomSelection = new Map(); updateAtomMarks(); }
  const previous = selected;
  selected = new Set(next.filter(group => groups.includes(group) && !group.hidden));
  for (const group of new Set([...previous, ...selected])) {
    colorGroup(group);
    group.row?.classList.toggle('selected', selected.has(group));
    group.row?.querySelector('.badge')?.setAttribute('aria-pressed', String(selected.has(group)));
  }
}
function selectGroup(group, toggle = false) {
  selectGroups(nextSelection(selected, group, toggle));
}
stage.signals.hovered.add(pick => {
  if (!gesture) {
    const group = groupAtPick(pick) || null;
    if (group === hovered) updatePointerCursor();
    else hoverGroup(group);
  }
});
function pointSegmentDistance2(px, py, ax, ay, bx, by) {
  const dx = bx - ax, dy = by - ay;
  const length2 = dx * dx + dy * dy;
  const t = length2 ? Math.max(0, Math.min(1, ((px - ax) * dx + (py - ay) * dy) / length2)) : 0;
  return (px - ax - t * dx) ** 2 + (py - ay - t * dy) ** 2;
}
function canvasPpiHover(x, y) {
  if (gesture || editGroup || drawMode) {
    if (hoveredPpiSource === 'canvas') hoverPpi(null, null, null);
    return;
  }
  const height = $('viewport').clientHeight;
  let nearest = null, distance2 = 8 ** 2;
  const project = point => {
    const screen = stage.viewerControls.getPositionOnCanvas(point);
    return [screen.x, height - screen.y];
  };
  for (const line of overlayLines) {
    if (!line.drawn || line.groupA.type !== 'protein' || line.groupB.type !== 'protein') continue;
    const key = ppiKey(line.groupA.id, line.groupB.id);
    if (!ppiCards.has(key)) continue;
    const [ax, ay] = project(new Vector3().copy(line.localA).applyMatrix4(line.groupA.component.matrix));
    const [bx, by] = project(new Vector3().copy(line.localB).applyMatrix4(line.groupB.component.matrix));
    if (![ax, ay, bx, by].every(Number.isFinite)) continue;
    const hit = pointSegmentDistance2(x, y, ax, ay, bx, by);
    if (hit < distance2) { nearest = { key, groups: [line.groupA, line.groupB] }; distance2 = hit; }
  }
  for (const site of overlayClashes) {
    if (!site.visible || site.groupA.type !== 'protein' || site.groupB.type !== 'protein') continue;
    const key = ppiKey(site.groupA.id, site.groupB.id);
    if (!ppiCards.has(key)) continue;
    const [sx, sy] = project(site.midpoint);
    const hit = (x - sx) ** 2 + (y - sy) ** 2;
    if (hit < distance2) { nearest = { key, groups: [site.groupA, site.groupB] }; distance2 = hit; }
  }
  if (nearest) hoverPpi(nearest.key, nearest.groups, 'canvas');
  else if (hoveredPpiSource === 'canvas') hoverPpi(null, null, null);
}
let ppiHoverFrame = 0;
let ppiPointer = null;
canvas.addEventListener('pointermove', event => {
  const rect = canvas.getBoundingClientRect();
  ppiPointer = { x: event.clientX - rect.left, y: event.clientY - rect.top };
  if (ppiHoverFrame) return;
  ppiHoverFrame = requestAnimationFrame(() => {
    ppiHoverFrame = 0;
    if (ppiPointer) canvasPpiHover(ppiPointer.x, ppiPointer.y);
  });
}, { passive: true });
canvas.addEventListener('pointerleave', () => {
  ppiPointer = null;
  if (hoveredPpiSource === 'canvas') hoverPpi(null, null, null);
});

function sendToStreamlit(type, data) {
  window.parent.postMessage({ isStreamlitMessage: true, type, ...data }, '*');
}
sendToStreamlit('streamlit:componentReady', { apiVersion: 1 });
function fitFrame() {
  let height = 850;
  try { height = window.parent.innerHeight; } catch {}
  sendToStreamlit('streamlit:setFrameHeight', { height });
}
fitFrame();
try { window.parent.addEventListener('resize', fitFrame); } catch {}
new ResizeObserver(() => {
  stage.handleResize();
  sizeContactPixels();
  positionClashMarkers(); positionDistanceLabels(); positionEditPreview();
}).observe(document.body);
stage.viewerControls.signals.changed.add(() => { positionClashMarkers(); positionDistanceLabels(); positionEditPreview(); });

function status(message) { $('status').textContent = message; }
function centeredPdb(group) {
  return group.atoms.map(atom => {
    const xyz = [atom.x, atom.y, atom.z].map((value, i) => (value - group.center[i]).toFixed(3).padStart(8)).join('');
    return atom.line.slice(0, 30) + xyz + atom.line.slice(54);
  }).join('\n') + '\nEND\n';
}
function world(group, atom, out = new Vector3()) {
  return out.set(atom.x - group.center[0], atom.y - group.center[1], atom.z - group.center[2]).applyMatrix4(group.component.matrix);
}
function nearbyLigandBond(group, x, y) {
  const store = group.component.structure.bondStore;
  let nearest = null, distance = 12 ** 2;
  for (let i = 0; i < store.count; i++) {
    const a = store.atomIndex1[i], b = store.atomIndex2[i];
    const from = stage.viewerControls.getPositionOnCanvas(world(group, group.atoms[a]));
    const to = stage.viewerControls.getPositionOnCanvas(world(group, group.atoms[b]));
    const dx = to.x - from.x, dy = to.y - from.y, length2 = dx * dx + dy * dy;
    if (length2 < 1) continue;
    const t = Math.max(0, Math.min(1, ((x - from.x) * dx + (y - from.y) * dy) / length2));
    if (t < 0.18 || t > 0.82) continue;
    const d2 = (x - from.x - t * dx) ** 2 + (y - from.y - t * dy) ** 2;
    if (d2 < distance) { distance = d2; nearest = [a, b]; }
  }
  return nearest;
}
function bondAt(group, a, b) {
  const store = group.component.structure.bondStore;
  for (let i = 0; i < store.count; i++) if (store.atomIndex1[i] === a && store.atomIndex2[i] === b ||
      store.atomIndex1[i] === b && store.atomIndex2[i] === a)
    return { group, kind: 'bond', a, b };
  return null;
}
const overlayAxis = new Vector3(0, 1, 0);
const emptySegment = new Matrix4().makeScale(0, 0, 0);
const segmentMid = new Vector3(), segmentDir = new Vector3(), segmentScale = new Vector3();
const segmentRotation = new Quaternion(), segmentMatrix = new Matrix4();
function setSegment(mesh, index, start, end) {
  segmentDir.subVectors(end, start);
  const length = segmentDir.length();
  if (length < 1e-5) { mesh.setMatrixAt(index, emptySegment); return; }
  segmentMid.addVectors(start, end).multiplyScalar(0.5);
  segmentRotation.setFromUnitVectors(overlayAxis, segmentDir.divideScalar(length));
  segmentScale.set(1, length, 1);
  segmentMatrix.compose(segmentMid, segmentRotation, segmentScale);
  mesh.setMatrixAt(index, segmentMatrix);
}
function editTarget(pick, x = stage.mouseObserver.canvasPosition.x, y = stage.mouseObserver.canvasPosition.y) {
  const picked = groupAtPick(pick);
  const group = picked || (!pick?.component ? editGroup : null);
  if (pick?.component && picked?.type !== 'ligand' || !group && !drawMode) return null;
  // NGL's atom pick follows the rendered sphere, including its edge at any zoom.
  if (Number.isInteger(pick?.atom?.index) && group?.atoms[pick.atom.index])
    return { group, kind: 'atom', index: pick.atom.index };
  const atom = pick?.closestBondAtom;
  let atomDistance2 = Infinity;
  if (Number.isInteger(atom?.index) && group?.atoms[atom.index]) {
    const point = stage.viewerControls.getPositionOnCanvas(world(group, group.atoms[atom.index]));
    atomDistance2 = (point.x - x) ** 2 + (point.y - y) ** 2;
    if (atomDistance2 <= 6 ** 2) return { group, kind: 'atom', index: atom.index };
  }
  let nearest = null, nearestDistance2 = 10 ** 2;
  const candidates = picked ? [picked] : visibleGroups().filter(item => item.type === 'ligand');
  for (const item of candidates) for (let index = 0; index < item.atoms.length; index++) {
    const pointAtom = item.atoms[index];
    if (pointAtom.element === 'H' || pointAtom.element === 'D') continue;
    const point = stage.viewerControls.getPositionOnCanvas(world(item, pointAtom));
    const d2 = (point.x - x) ** 2 + (point.y - y) ** 2;
    if (d2 < nearestDistance2) {
      nearestDistance2 = d2;
      nearest = { group: item, kind: 'atom', index };
    }
  }
  if (nearest) return nearest;
  if (!group) return null;
  const bond = nearbyLigandBond(group, x, y);
  if (bond) return bondAt(group, bond[0], bond[1]);
  return atomDistance2 <= 12 ** 2 ? { group, kind: 'atom', index: atom.index } : null;
}
function showEditPreview(target) {
  editPreview = target;
  positionEditPreview();
  updatePointerCursor();
}
function positionEditPreview() {
  const atomMarker = $('edit-atom-preview'), bondMarker = $('edit-bond-preview');
  atomMarker.classList.toggle('connect', !!editPreview?.connect);
  atomMarker.classList.toggle('blocked', !!editPreview?.blocked);
  atomMarker.hidden = true;
  bondMarker.hidden = true;
  const target = editPreview;
  if (!target || !groups.includes(target.group) || target.group.hidden) return;
  const height = $('viewport').clientHeight;
  const project = index => stage.viewerControls.getPositionOnCanvas(world(target.group, target.group.atoms[index]));
  if (target.kind === 'atom' && target.group.atoms[target.index]) {
    const point = project(target.index);
    atomMarker.style.left = `${point.x}px`;
    atomMarker.style.top = `${height - point.y}px`;
    atomMarker.hidden = false;
  } else if (target.kind === 'bond' && target.group.atoms[target.a] && target.group.atoms[target.b]) {
    const a = project(target.a), b = project(target.b);
    bondMarker.style.left = `${a.x}px`;
    bondMarker.style.top = `${height - a.y}px`;
    bondMarker.style.width = `${Math.hypot(b.x - a.x, b.y - a.y)}px`;
    bondMarker.style.transform = `rotate(${Math.atan2(a.y - b.y, b.x - a.x)}rad)`;
    bondMarker.hidden = false;
  }
}
function positionClashMarkers() {
  const width = $('viewport').clientWidth, height = $('viewport').clientHeight;
  for (let i = 0; i < clashMarkers.length; i++) {
    const marker = clashMarkers[i], site = overlayClashes[i];
    if (!site?.visible) { marker.hidden = true; continue; }
    const label = marker.distanceLabel;
    label.hidden = !$('distances').checked;
    if (!label.hidden) {
      const value = `${site.distance.toFixed(1)} Å`;
      if (label.textContent !== value) label.textContent = value;
    }
    const point = stage.viewerControls.getPositionOnCanvas(site.midpoint);
    const x = point.x, y = height - point.y;
    marker.hidden = !Number.isFinite(x) || !Number.isFinite(y) || x < 0 || x > width || y < 0 || y > height;
    if (!marker.hidden) { marker.style.left = `${x}px`; marker.style.top = `${y}px`; }
  }
}
function positionDistanceLabels() {
  if (!$('distances').checked) return;
  const width = $('viewport').clientWidth, height = $('viewport').clientHeight;
  const placed = [];
  for (let i = 0; i < distanceLabels.length; i++) {
    const label = distanceLabels[i], line = overlayLines[i];
    if (!line?.visible) { label.hidden = true; continue; }
    const point = stage.viewerControls.getPositionOnCanvas(line.midpoint);
    const x = point.x, y = height - point.y;
    if (!Number.isFinite(x) || !Number.isFinite(y) || x < 0 || x > width || y < 0 || y > height ||
        placed.some(other => Math.abs(x - other.x) < 30 && Math.abs(y - other.y) < 16)) {
      label.hidden = true; continue;
    }
    placed.push({ x, y });
    const value = `${line.distance.toFixed(1)} Å`;
    if (label.textContent !== value) label.textContent = value;
    if (label.dataset.kind !== line.kind) {
      label.style.color = contactColors[line.kind];
      label.dataset.kind = line.kind;
    }
    label.style.left = `${x}px`;
    label.style.top = `${y}px`;
    label.hidden = false;
  }
}
$('distances').addEventListener('change', event => {
  if (event.target.checked && !distanceLabels.length) {
    for (let i = 0; i < DISTANCE_LIMIT; i++) {
      const label = document.createElement('span');
      label.className = 'distance-label';
      label.hidden = true;
      $('distance-labels').append(label);
      distanceLabels.push(label);
    }
  }
  if (event.target.checked) updateOverlayPositions();
  else {
    for (const label of distanceLabels) label.hidden = true;
    positionClashMarkers();
  }
});
// Thinned-out contact lines are drawn while their protein pair, or a ligand they involve, is hovered.
const revealsLine = line => hoveredPpi?.key === line.pair ||
  hovered?.type === 'ligand' && (hovered === line.groupA || hovered === line.groupB);
function refreshRevealedContacts() {
  if (overlayLines.some(line => line.winnowed)) updateOverlayPositions();
}
function updateOverlayPositions() {
  const a = new Vector3(), b = new Vector3(), start = new Vector3(), end = new Vector3();
  const activeResidues = new Set();
  const visibleGroupSet = new Set(visibleGroups());
  for (let i = 0; i < overlayLines.length; i++) {
    const line = overlayLines[i];
    line.visible = false;
    line.drawn = false;
    if (!visibleGroupSet.has(line.groupA) || !visibleGroupSet.has(line.groupB)) {
      contactPositions.fill(0, line.mark * 6, line.mark * 6 + 6);
      continue;
    }
    a.copy(line.localA).applyMatrix4(line.groupA.component.matrix);
    b.copy(line.localB).applyMatrix4(line.groupB.component.matrix);
    const cutoff = contactCutoffs[line.kind] || 5.8;
    if (line.winnowed && !revealsLine(line) || a.distanceToSquared(b) > cutoff * cutoff) {
      contactPositions.fill(0, line.mark * 6, line.mark * 6 + 6);
      continue;
    }
    a.toArray(contactPositions, line.mark * 6);
    b.toArray(contactPositions, line.mark * 6 + 3);
    line.drawn = true;
    if ($('distances').checked && i < DISTANCE_LIMIT) {
      line.visible = true;
      line.distance = a.distanceTo(b);
      if (!line.midpoint) line.midpoint = new Vector3();
      line.midpoint.addVectors(a, b).multiplyScalar(0.5);
    }
    activeResidues.add(line.groupA.id + '|' + line.aResidue);
    activeResidues.add(line.groupB.id + '|' + line.bResidue);
  }
  contactGeometry.attributes.instanceStart.data.needsUpdate = true;
  for (let i = 0; i < overlayClashes.length; i++) {
    const site = overlayClashes[i];
    site.visible = false;
    if (!visibleGroupSet.has(site.groupA) || !visibleGroupSet.has(site.groupB)) continue;
    a.copy(site.localA).applyMatrix4(site.groupA.component.matrix);
    b.copy(site.localB).applyMatrix4(site.groupB.component.matrix);
    const distance2 = a.distanceToSquared(b);
    if (distance2 >= site.limit ** 2) continue;
    site.visible = true;
    if ($('distances').checked) site.distance = Math.sqrt(distance2);
    if (!site.midpoint) site.midpoint = new Vector3();
    site.midpoint.addVectors(a, b).multiplyScalar(0.5);
    activeResidues.add(site.groupA.id + '|' + site.aResidue);
    activeResidues.add(site.groupB.id + '|' + site.bResidue);
  }
  for (let i = 0; i < stickOwners.length; i++) {
    const item = stickOwners[i];
    if (!visibleGroupSet.has(item.group) || !activeResidues.has(item.group.id + '|' + item.bond.residue)) {
      stickMesh.setMatrixAt(i, emptySegment); continue;
    }
    world(item.group, item.bond.a, a);
    world(item.group, item.bond.b, b);
    start.copy(a).lerp(b, item.from);
    end.copy(a).lerp(b, item.to);
    setSegment(stickMesh, i, start, end);
  }
  stickMesh.instanceMatrix.needsUpdate = true;
  positionClashMarkers();
  positionDistanceLabels();
  updateAtomMarks();
  stage.viewer.requestRender();
}
function transform(group) {
  return { position: group.component.position.toArray(), rotation: group.component.quaternion.toArray() };
}
function applyTransform(group, state) {
  group.component.position.fromArray(state.position);
  group.component.quaternion.fromArray(state.rotation);
  group.component.updateMatrix();
}
function atomSnapshot(group) {
  return { center: [...group.center], atoms: group.atoms.map(atom => [atom.x, atom.y, atom.z]), transform: transform(group) };
}
function ligandWorldSnapshot(positions) {
  const center = [0, 0, 0];
  for (const point of positions) for (let axis = 0; axis < 3; axis++) center[axis] += point[axis] / positions.length;
  return { center, atoms: positions, transform: { position: center, rotation: [0, 0, 0, 1] } };
}
function syncAtomWorkers(group) {
  const positions = group.atoms.filter(atom => atom.element !== 'H' && atom.element !== 'D')
    .map(atom => [atom.x - group.center[0], atom.y - group.center[1], atom.z - group.center[2]]);
  const chemistryPositions = group.atoms.map(atom => [atom.x - group.center[0], atom.y - group.center[1], atom.z - group.center[2]]);
  const message = { type: 'updateAtoms', id: group.id, positions, chemistryPositions };
  analysis.postMessage(message);
  liveAnalysis.postMessage(message);
}
function applyAtomSnapshot(group, snapshot) {
  group.center = [...snapshot.center];
  const store = group.component.structure.atomStore;
  group.atoms.forEach((atom, i) => {
    [atom.x, atom.y, atom.z] = snapshot.atoms[i];
    store.x[i] = atom.x - group.center[0];
    store.y[i] = atom.y - group.center[1];
    store.z[i] = atom.z - group.center[2];
  });
  group.component.structure.refreshPosition();
  updateLocalBounds(group);
  group.component.updateRepresentations({ position: true });
  applyTransform(group, snapshot.transform);
  syncAtomWorkers(group);
  updateAtomMarks();
  stage.viewer.requestRender();
}
// Each tetrahedral centre's handedness is remembered by atom name, the first time it appears with valid geometry
// (a loaded structure, or a drawn centre right after an edit), so Optimize keeps the designated stereoisomer.
const stereoKey = atom => `${atom.residue}|${atom.line.slice(12, 16).trim()}`;
function resolveStereo(group) {
  const index = new Map(group.atoms.map((atom, i) => [stereoKey(atom), i]));
  return (group.stereo || []).flatMap(([center, a, b, c, sign]) => {
    const found = [center, a, b, c].map(key => index.get(key));
    return found.every(Number.isInteger) ? [[...found, sign]] : [];
  });
}
function rememberStereo(group) {
  if (group.type !== 'ligand') return;
  try {
    const keys = group.atoms.map(stereoKey);
    if (new Set(keys).size !== keys.length) return;
    const graph = ligandGraph(group);
    const bonded = new Set(graph.bonds.flatMap(([a, b]) => [`${a}:${b}`, `${b}:${a}`]));
    const valid = resolveStereo(group).filter(([j, a, b, c]) => [a, b, c].every(i => bonded.has(`${j}:${i}`)));
    const known = new Set(valid.map(record => record[0]));
    group.stereo = valid.map(([j, a, b, c, sign]) => [keys[j], keys[a], keys[b], keys[c], sign]);
    for (const [j, a, b, c, sign] of captureStereo(graph.atoms, graph.bonds))
      if (!known.has(j)) group.stereo.push([keys[j], keys[a], keys[b], keys[c], sign]);
  } catch { /* no record is kept; Optimize falls back to the current geometry */ }
}
function ligandInput(group) {
  const store = group.component.structure.atomStore;
  if (store.count !== group.atoms.length || group.atoms.some((atom, i) =>
    Math.abs(store.x[i] - atom.x + group.center[0]) > 0.03 ||
    Math.abs(store.y[i] - atom.y + group.center[1]) > 0.03 ||
    Math.abs(store.z[i] - atom.z + group.center[2]) > 0.03)) return null;
  const bondStore = group.component.structure.bondStore;
  const bonds = Array.from({ length: bondStore.count }, (_, i) => [bondStore.atomIndex1[i], bondStore.atomIndex2[i], bondStore.bondOrder[i] || 1]);
  return { stereo: resolveStereo(group), atoms: group.atoms.map(atom => {
    const point = world(group, atom);
    return { x: point.x, y: point.y, z: point.z, element: atom.element, residue: atom.residue };
  }), bonds };
}
function ligandGraph(group) {
  const store = group.component.structure.atomStore;
  if (store.count !== group.atoms.length) throw new Error('Ligand atom mapping is unavailable.');
  const bonds = group.component.structure.bondStore;
  return {
    atoms: group.atoms.map((atom, i) => ({ x: atom.x, y: atom.y, z: atom.z, element: atom.element,
      formalCharge: store.formalCharge?.[i] || 0 })),
    lines: group.atoms.map(atom => atom.line),
    bonds: Array.from({ length: bonds.count }, (_, i) => [bonds.atomIndex1[i], bonds.atomIndex2[i], bonds.bondOrder[i] || 1]),
    center: [...group.center], transform: transform(group)
  };
}
function downloadText(text, filename, type) {
  const url = URL.createObjectURL(new Blob([text], { type }));
  const link = document.createElement('a');
  link.href = url;
  link.download = filename;
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(url), 10000);
}
function exportPdb() {
  if (loadCount || gesture || optimizationPending) return;
  try {
    const structures = visibleGroups().map(group => {
      const bonds = group.type === 'ligand' ? group.component.structure.bondStore : null;
      const store = group.component.structure.atomStore;
      return { type: group.type, atoms: group.atoms.map((atom, i) => {
        const point = world(group, atom);
        return { line: atom.line, element: atom.element, formalCharge: store.formalCharge?.[i] || 0,
          x: point.x, y: point.y, z: point.z };
      }), bonds: bonds && Array.from({ length: bonds.count }, (_, i) =>
        [bonds.atomIndex1[i], bonds.atomIndex2[i], bonds.bondOrder[i] || 1]) };
    });
    downloadText(scenePdb(structures), 'evdock.pdb', 'chemical/x-pdb');
    status('');
  } catch (error) { status(error.message); }
}
function exportLigand(group) {
  try {
    const graph = ligandGraph(group);
    const atoms = graph.atoms.map(atom => {
      const point = world(group, atom);
      return { ...atom, x: point.x, y: point.y, z: point.z };
    });
    downloadText(ligandSdf(atoms, graph.bonds, group.name),
      `${group.name.replace(/\.sdf$/i, '').replace(/[^a-z0-9._-]+/gi, '_').slice(0, 80) || 'molecule'}.sdf`,
      'chemical/x-mdl-sdfile');
  } catch (error) { status(error.message); }
}
function heavyGraph(graph) {
  const index = new Map(), atoms = [];
  const lines = [];
  graph.atoms.forEach((atom, i) => {
    if (atom.element === 'H' || atom.element === 'D') return;
    index.set(i, atoms.length);
    atoms.push(atom);
    lines.push(graph.lines[i]);
  });
  return { atoms, lines, bonds: graph.bonds.flatMap(([a, b, order]) =>
    index.has(a) && index.has(b) ? [[index.get(a), index.get(b), order]] : []), index };
}
function workerModel(group) {
  const chemistryAtoms = group.atoms.map(atom => ({
    x: atom.x - group.center[0], y: atom.y - group.center[1], z: atom.z - group.center[2],
    element: atom.element, residue: atom.residue, resName: atom.line.slice(17, 20).trim(), atomName: atom.atomName,
    formalCharge: /^\d[+-]$/.test(atom.line.slice(78, 80)) ? Number(atom.line[78]) * (atom.line[79] === '-' ? -1 : 1) : undefined
  }));
  const model = { id: group.id, source: group.source, type: group.type, chemistryAtoms,
    atoms: chemistryAtoms.filter(atom => atom.element !== 'H' && atom.element !== 'D') };
  // The original SDF or an edited graph retains bond orders; PDB reconstruction
  // can contain guessed connectivity and does not establish ligand chemistry.
  if (group.type === 'ligand' && group.sourceFormat === 'sdf' && group.nglStructure &&
      group.component.structure.atomStore.count === group.atoms.length) {
    const store = group.component.structure.atomStore;
    const aligned = group.atoms.every((atom, i) =>
      Math.abs(store.x[i] - chemistryAtoms[i].x) < 0.03 &&
      Math.abs(store.y[i] - chemistryAtoms[i].y) < 0.03 &&
      Math.abs(store.z[i] - chemistryAtoms[i].z) < 0.03);
    if (!aligned) return model;
    const bonds = group.component.structure.bondStore;
    chemistryAtoms.forEach((atom, i) => { atom.formalCharge = store.formalCharge?.[i] ?? 0; });
    model.chemistryBonds = Array.from({ length: bonds.count }, (_, i) =>
      [bonds.atomIndex1[i], bonds.atomIndex2[i], bonds.bondOrder[i]]);
  }
  return model;
}
function syncWorkerModel(group) {
  const model = workerModel(group);
  analysis.postMessage({ type: 'add', group: model });
  liveAnalysis.postMessage({ type: 'add', group: model, fastOnly: true });
}
async function applyLigandGraph(group, graph) {
  const structure = await NGL.autoLoad(new Blob([ligandSdf(graph.atoms, graph.bonds, group.name)],
    { type: 'chemical/x-mdl-sdfile' }), { ext: 'sdf', firstModelOnly: true });
  const parsed = parsePdb(new NGL.PdbWriter(structure).getData(), group.sourceName);
  if (parsed.length !== 1 || parsed[0].atoms.length !== graph.atoms.length)
    throw new Error('Edited ligand could not be loaded.');
  const previous = { component: group.component, atoms: group.atoms, center: group.center,
    nglStructure: group.nglStructure, fitAtoms: group.fitAtoms,
    localBounds: group.localBounds, representation: group.representation };
  try {
    group.atoms = parsed[0].atoms.map((atom, i) => {
      const line = graph.lines[i];
      return { ...atom, line, atomName: line.slice(12, 16).trim(),
        residue: line.slice(17, 20).trim() + ' ' + (line[21].trim() || '_') + line.slice(22, 27).trim() };
    });
    group.center = [...graph.center];
    group.nglStructure = structure;
    updateLocalBounds(group);
    await mountGroup(group, false);
    applyTransform(group, graph.transform);
    stage.removeComponent(previous.component);
    if (editPreview?.group === group) showEditPreview(null);
    rememberStereo(group);
    syncWorkerModel(group);
    renderGroups();
    stage.viewer.requestRender();
  } catch (error) {
    Object.assign(group, previous);
    throw error;
  }
}
function stopEditing(render = true) {
  stopSelection(false);
  editGroup = null;
  drawMode = false;
  editTool = 'C';
  colorGroup(hovered);
  drawCandidate = null;
  showEditPreview(null);
  $('draw-preview').hidden = true;
  if (render) renderGroups();
}
function stopSelection(render = true) {
  selectionMode = null;
  selectionStroke = null;
  $('lasso-layer').hidden = true;
  $('lasso-path').setAttribute('d', '');
  if (render) renderGroups();
}
function startSelection(mode) {
  if (loadCount || optimizationPending || gesture || !visibleGroups().length) return;
  if (selectionMode === mode) { stopSelection(); return; }
  stopEditing(false);
  selectionMode = mode;
  $('lasso-layer').hidden = false;
  hoverGroup(null);
  if (hoveredPpi) hoverPpi(null, null, null);
  renderGroups();
}
function startEditing(group) {
  if (editGroup === group && !drawMode) return;
  if (!editGroup && !drawMode) editTool = 'C';
  selectGroups([]);
  if (editGroup && editGroup !== group) stopEditing(false);
  drawMode = false;
  editGroup = group;
  colorGroup(hovered);
  showEditPreview(null);
  renderGroups();
  updateHistoryButtons();
}
function startDrawing(tool = 'C') {
  selectGroups([]);
  stopEditing(false);
  if (!visibleGroups().length) {
    stage.viewerControls.distance(22);
    stage.viewer.camera.updateMatrixWorld();
  }
  drawMode = true;
  colorGroup(hovered);
  editTool = tool;
  renderGroups();
  updateHistoryButtons();
}
function pointOnViewPlane(x, y, reference = null) {
  const viewer = stage.viewer;
  const center = reference || visibleGroups().reduce((sum, group) => sum.add(group.component.getCenter()), new Vector3());
  if (!reference && visibleGroups().length) center.divideScalar(visibleGroups().length);
  const depth = center.clone().add(viewer.translationGroup.position)
    .applyMatrix4(viewer.rotationGroup.matrix).project(viewer.camera).z;
  return new Vector3(2 * x / $('viewport').clientWidth - 1,
    2 * y / $('viewport').clientHeight - 1, depth).unproject(viewer.camera)
    .applyMatrix4(viewer.rotationGroup.matrix.clone().invert())
    .sub(viewer.translationGroup.position);
}
const visibleTransforms = () => visibleGroups().map(group => ({ id: group.id, matrix: group.component.matrix.toArray() }));
const editBusy = group => optimizationPending || loadCount || gesture || group !== editGroup;
function ligandSnapshot(group) {
  try { const before = ligandGraph(group); return { before, heavy: heavyGraph(before) }; }
  catch (error) { status(error.message); return null; }
}
// Failed edits must not leave the interface panel marked stale.
function failEdit(error) {
  status(error.message);
  renderedRevision = analysisRevision;
  renderInterfaces(displayedPairs);
}
function placeStandalone(x, y, preferred = null, repeats = 1, pegSide = null, pegPath = null) {
  if ((!drawMode && !editGroup) || loadCount || optimizationPending) return;
  const point = pointOnViewPlane(x, y);
  const orientation = viewOrientation();
  const right = new Vector3(1, 0, 0).applyQuaternion(orientation);
  const up = new Vector3(0, 1, 0).applyQuaternion(orientation);
  optimizationPending = true;
  status('');
  const revision = ++analysisRevision;
  pendingPlacedFragment = { revision };
  updateHistoryButtons();
  analysis.postMessage({ type: 'placeFragment', revision, kind: editTool, repeats, pegSide, pegPath,
    center: point.toArray(), right: right.toArray(), up: up.toArray(), preferred, id: null,
    transforms: visibleTransforms() });
}
async function completePlacedFragment(data) {
  if (!pendingPlacedFragment || data.revision !== pendingPlacedFragment.revision) return;
  pendingPlacedFragment = null;
  try {
    if (!data.result?.atoms?.length) throw new Error('Group could not be placed.');
    const group = (await addStructure(ligandSdf(data.result.atoms, data.result.bonds, 'Molecule'),
      'Molecule', 'sdf', false))[0];
    drawMode = false;
    editGroup = group;
    recordAction({ type: 'create', group, index: groups.indexOf(group) });
    renderGroups();
    status('');
  } catch (error) { failEdit(error); }
  finally { optimizationPending = false; updateHistoryButtons(); }
}
async function eraseLigandAtom(group, pickedIndex) {
  if (editBusy(group)) return;
  const snapshot = ligandSnapshot(group);
  if (!snapshot) return;
  const { before, heavy } = snapshot;
  const index = heavy.index.get(pickedIndex);
  if (index === undefined) { status('Choose a ligand heavy atom.'); return; }
  const parts = removeAtomComponents(heavy, index);
  if (parts) await applyRemovedLigandGraph(group, before, parts);
}
async function eraseLigandBond(group, pickedA, pickedB) {
  if (editBusy(group)) return;
  const snapshot = ligandSnapshot(group);
  if (!snapshot) return;
  const { before, heavy } = snapshot;
  const a = heavy.index.get(pickedA), b = heavy.index.get(pickedB);
  if (a === undefined || b === undefined) return;
  const parts = removeBondComponents(heavy, a, b);
  if (parts) await applyRemovedLigandGraph(group, before, parts);
}
async function applyRemovedLigandGraph(group, before, parts) {
  showEditPreview(null);
  if (!parts.length) {
    const state = removeGroup(group);
    if (state) recordAction({ type: 'delete', group, ...state });
    return;
  }
  const after = { ...before, ...parts[0] };
  const fragments = parts.slice(1).map(part => ({
    sdf: ligandSdf(part.atoms.map(atom => {
      const point = world(group, atom);
      return { x: point.x, y: point.y, z: point.z, element: atom.element,
        formalCharge: atom.formalCharge };
    }), part.bonds, 'Molecule')
  }));
  optimizationPending = true;
  updateHistoryButtons();
  const children = [];
  try {
    await applyLigandGraph(group, after);
    for (const fragment of fragments) {
      const child = (await addStructure(fragment.sdf, 'Molecule', 'sdf', false))[0];
      children.push({ group: child, index: groups.indexOf(child) });
    }
    recordAction(fragments.length ? { type: 'splitLigand', group, before, after, children } :
      { type: 'ligandGraph', group, before, after });
    renderGroups();
    status('');
    scoreBoth();
  } catch (error) {
    for (const child of children) removeGroup(child.group);
    if (children.length || fragments.length) await applyLigandGraph(group, before).catch(() => {});
    status(error.message);
  }
  finally {
    optimizationPending = false;
    updateHistoryButtons();
  }
}
function connectLigandAtoms(group, firstPickedIndex, secondPickedIndex) {
  if (editBusy(group)) return;
  const snapshot = ligandSnapshot(group);
  if (!snapshot) return;
  const { before, heavy } = snapshot;
  const start = heavy.index.get(firstPickedIndex), end = heavy.index.get(secondPickedIndex);
  if (start === undefined || end === undefined || start === end) return;
  if (!canCloseRing(heavy.atoms, heavy.bonds, start, end, 1)) {
    status('Choose two unbonded atoms with free valence in the same ligand.');
    return;
  }
  if (world(group, heavy.atoms[start]).distanceTo(world(group, heavy.atoms[end])) > 6) {
    status('Ring ends need to be within 6 Å.');
    return;
  }
  const worldAtoms = heavy.atoms.map(atom => {
    const point = world(group, atom);
    return { x: point.x, y: point.y, z: point.z, element: atom.element, formalCharge: atom.formalCharge };
  });
  optimizationPending = true;
  status('');
  if (analysisTimer) clearTimeout(analysisTimer);
  analysisTimer = null;
  scorePending.fast = scorePending.full = null;
  const revision = ++analysisRevision;
  pendingRing = { group, before, heavy, start, end, order: 1, revision };
  updateHistoryButtons();
  analysis.postMessage({ type: 'closeRing', revision, id: group.id, atoms: worldAtoms,
    bonds: heavy.bonds, start, end, order: 1,
    transforms: visibleTransforms() });
}
function connectLigandGroups(a, pickedA, b, pickedB) {
  if (optimizationPending || loadCount || gesture || a === b || a.type !== 'ligand' || b.type !== 'ligand') return;
  let beforeA, beforeB, heavyA, heavyB;
  try {
    beforeA = ligandGraph(a); beforeB = ligandGraph(b);
    heavyA = heavyGraph(beforeA); heavyB = heavyGraph(beforeB);
  } catch (error) { status(error.message); return; }
  const aIndex = heavyA.index.get(pickedA), bIndex = heavyB.index.get(pickedB);
  if (aIndex === undefined || bIndex === undefined ||
      !canGrow(heavyA.atoms, heavyA.bonds, aIndex, 1, heavyB.atoms[bIndex].element) ||
      !canGrow(heavyB.atoms, heavyB.bonds, bIndex, 1, heavyA.atoms[aIndex].element)) {
    status('Attachment exceeds available valence.'); return;
  }
  const inWorld = (group, heavy) => heavy.atoms.map(atom => {
    const point = world(group, atom);
    return { ...atom, x: point.x, y: point.y, z: point.z };
  });
  optimizationPending = true;
  status('');
  if (analysisTimer) clearTimeout(analysisTimer);
  analysisTimer = null;
  scorePending.fast = scorePending.full = null;
  const revision = ++analysisRevision;
  pendingJoin = { a, b, beforeA, heavyA, heavyB, aIndex, bIndex, revision };
  updateHistoryButtons();
  analysis.postMessage({ type: 'joinLigands', revision, id: a.id, bId: b.id,
    aAtoms: inWorld(a, heavyA), aBonds: heavyA.bonds, aIndex,
    bAtoms: inWorld(b, heavyB), bBonds: heavyB.bonds, bIndex,
    transforms: visibleTransforms() });
}
async function completeJoinedLigands(data) {
  if (!pendingJoin || data.revision !== pendingJoin.revision || data.id !== pendingJoin.a.id ||
      data.bId !== pendingJoin.b.id) return;
  const { a, b, beforeA, heavyA, heavyB, aIndex, bIndex } = pendingJoin;
  pendingJoin = null;
  try {
    if (!Array.isArray(data.atoms) || data.atoms.length !== heavyB.atoms.length ||
        !data.atoms.every(atom => [atom.x, atom.y, atom.z].every(Number.isFinite)))
      throw new Error('Molecules could not be joined.');
    const inverse = a.component.matrix.clone().invert(), center = new Vector3(...a.center);
    const atomsB = data.atoms.map(atom => {
      const point = new Vector3(atom.x, atom.y, atom.z).applyMatrix4(inverse).add(center);
      return { ...atom, x: point.x, y: point.y, z: point.z };
    });
    const offset = heavyA.atoms.length;
    const linesB = atomsB.map((atom, i) => addedAtomLine(heavyA.lines[aIndex], offset + i, atom.element));
    const afterA = { ...beforeA, atoms: [...heavyA.atoms, ...atomsB],
      lines: [...heavyA.lines, ...linesB],
      bonds: [...heavyA.bonds, ...heavyB.bonds.map(([x, y, order]) => [x + offset, y + offset, order]),
        [aIndex, bIndex + offset, 1]] };
    await applyLigandGraph(a, afterA);
    const state = removeGroup(b);
    if (!state) throw new Error('Molecules could not be joined.');
    recordAction({ type: 'joinLigands', a, b, index: state.index, beforeA, afterA });
    status('');
    scoreBoth();
  } catch (error) { failEdit(error); }
  finally { optimizationPending = false; updateHistoryButtons(); }
}
function bridgePeg(candidate, targetGroup, targetIndex, drag) {
  const a = candidate.group, b = targetGroup;
  let beforeA, heavyA, heavyB;
  try {
    beforeA = ligandGraph(a);
    heavyA = heavyGraph(beforeA);
    heavyB = a === b ? null : heavyGraph(ligandGraph(b));
  } catch (error) { status(error.message); return; }
  const anchor = heavyA.index.get(candidate.index);
  const target = a === b ? heavyA.index.get(targetIndex) : heavyB?.index.get(targetIndex);
  if (anchor === undefined || target === undefined || a === b && anchor === target) return;
  const inWorld = (group, graph) => graph.atoms.map(atom => {
    const point = world(group, atom);
    return { ...atom, x: point.x, y: point.y, z: point.z };
  });
  const atomsA = inWorld(a, heavyA), atomsB = heavyB ? inWorld(b, heavyB) : [];
  const offset = atomsA.length;
  const atoms = [...atomsA, ...atomsB];
  const bonds = [...heavyA.bonds, ...(heavyB?.bonds || []).map(([x, y, order]) =>
    [x + offset, y + offset, order])];
  const end = target + (heavyB ? offset : 0);
  const pegPath = [...drag.path.slice(0, -1), [atoms[end].x, atoms[end].y, atoms[end].z]];
  if (!canGrow(atoms, bonds, anchor, 1, atoms[end].element) ||
      !canGrow(atoms, bonds, end, 1, atoms[anchor].element)) {
    status('Attachment exceeds available valence.'); return;
  }
  optimizationPending = true;
  status('');
  const revision = ++analysisRevision;
  pendingPegBridge = { a, b, beforeA, heavyA, heavyB, anchor, revision };
  updateHistoryButtons();
  analysis.postMessage({ type: 'bridgePeg', revision, id: a.id, bId: b.id,
    atoms, bonds, anchor, target: end, repeats: drag.repeats,
    preferred: drag.direction, pegSide: drag.side, pegPath,
    transforms: visibleTransforms() });
}
async function completePegBridge(data) {
  if (!pendingPegBridge || data.revision !== pendingPegBridge.revision) return;
  const { a, b, beforeA, heavyA, heavyB, anchor } = pendingPegBridge;
  pendingPegBridge = null;
  try {
    const result = data.result;
    if (!result?.atoms?.length || !result.atoms.every(atom =>
      [atom.x, atom.y, atom.z].every(Number.isFinite)))
      throw new Error('PEG could not connect these atoms.');
    const inverse = a.component.matrix.clone().invert(), center = new Vector3(...a.center);
    const localAtoms = result.atoms.map(atom => {
      const point = new Vector3(atom.x, atom.y, atom.z).applyMatrix4(inverse).add(center);
      return { ...atom, x: point.x, y: point.y, z: point.z };
    });
    const lines = [...heavyA.lines, ...(heavyB?.lines || [])];
    for (let i = lines.length; i < localAtoms.length; i++)
      lines.push(addedAtomLine(heavyA.lines[anchor], i, localAtoms[i].element));
    const afterA = { ...beforeA, atoms: localAtoms, lines, bonds: result.bonds };
    await applyLigandGraph(a, afterA);
    if (a === b) recordAction({ type: 'ligandGraph', group: a, before: beforeA, after: afterA });
    else {
      const state = removeGroup(b);
      if (!state) throw new Error('Molecules could not be joined.');
      recordAction({ type: 'joinLigands', a, b, index: state.index, beforeA, afterA });
    }
    scoreBoth();
  } catch (error) { failEdit(error); }
  finally { optimizationPending = false; updateHistoryButtons(); }
}
async function completeRing(data) {
  if (!pendingRing || data.revision !== pendingRing.revision || data.id !== pendingRing.group.id) return;
  const { group, before, heavy, start, end, order } = pendingRing;
  pendingRing = null;
  await completeBondGeometry(data, { group, before, heavy },
    [...heavy.bonds, [start, end, order]], 'Ring geometry could not be relaxed.');
}
async function setLigandBondOrder(group, firstPickedIndex, secondPickedIndex) {
  if (editBusy(group)) return;
  const snapshot = ligandSnapshot(group);
  if (!snapshot) return;
  const { before, heavy } = snapshot;
  const start = heavy.index.get(firstPickedIndex), end = heavy.index.get(secondPickedIndex);
  if (start === undefined || end === undefined) return;
  const bondIndex = heavy.bonds.findIndex(([a, b]) => a === start && b === end || a === end && b === start);
  if (bondIndex < 0) return;
  const next = nextAllowedBondOrder(heavy.atoms, heavy.bonds, bondIndex);
  if (!next) return;
  const { order } = next;
  if (next.rearranged) {
    const after = { ...before, atoms: heavy.atoms, lines: heavy.lines, bonds: next.bonds };
    optimizationPending = true;
    updateHistoryButtons();
    try {
      await applyLigandGraph(group, after);
      recordAction({ type: 'ligandGraph', group, before, after });
      status('');
      scoreBoth();
    } catch (error) { failEdit(error); }
    finally { optimizationPending = false; updateHistoryButtons(); }
    return;
  }
  const atoms = heavy.atoms.map(atom => {
    const point = world(group, atom);
    return { x: point.x, y: point.y, z: point.z, element: atom.element, formalCharge: atom.formalCharge };
  });
  optimizationPending = true;
  status('');
  if (analysisTimer) clearTimeout(analysisTimer);
  analysisTimer = null;
  scorePending.fast = scorePending.full = null;
  const revision = ++analysisRevision;
  pendingBond = { group, before, heavy, bondIndex, order, revision };
  updateHistoryButtons();
  analysis.postMessage({ type: 'editBondOrder', revision, id: group.id, atoms,
    bonds: heavy.bonds, start, end, order,
    transforms: visibleTransforms() });
}
async function completeBondOrder(data) {
  if (!pendingBond || data.revision !== pendingBond.revision || data.id !== pendingBond.group.id) return;
  const { group, before, heavy, bondIndex, order } = pendingBond;
  pendingBond = null;
  await completeBondGeometry(data, { group, before, heavy },
    heavy.bonds.map((bond, i) => i === bondIndex ? [bond[0], bond[1], order] : bond),
    'Bond geometry could not be relaxed.');
}
async function completeBondGeometry(data, { group, before, heavy }, bonds, errorMessage) {
  try {
    if (!Array.isArray(data.positions) || data.positions.length !== heavy.atoms.length ||
        !data.positions.every(point => point.length === 3 && point.every(Number.isFinite)))
      throw new Error(errorMessage);
    const inverse = group.component.matrix.clone().invert();
    const atoms = heavy.atoms.map((atom, i) => {
      const point = new Vector3(...data.positions[i]).applyMatrix4(inverse).add(new Vector3(...group.center));
      return { ...atom, x: point.x, y: point.y, z: point.z };
    });
    const after = { ...before, atoms, lines: heavy.lines, bonds };
    await applyLigandGraph(group, after);
    recordAction({ type: 'ligandGraph', group, before, after });
    scoreBoth();
  } catch (error) { status(error.message); }
  finally {
    optimizationPending = false;
    updateHistoryButtons();
  }
}
function growLigandAtom(group, pickedIndex, preferred = null, element = editTool) {
  if (editBusy(group)) return;
  const snapshot = ligandSnapshot(group);
  if (!snapshot) return;
  const { before, heavy } = snapshot;
  const anchor = heavy.index.get(pickedIndex);
  if (anchor === undefined) { status('Choose a ligand heavy atom.'); return; }
  if (!canGrow(heavy.atoms, heavy.bonds, anchor, 1, element)) {
    status('Bond order exceeds available valence.'); return;
  }
  const worldAtoms = heavy.atoms.map(atom => {
    const point = world(group, atom);
    return { x: point.x, y: point.y, z: point.z, element: atom.element, formalCharge: atom.formalCharge };
  });
  optimizationPending = true;
  status('');
  if (analysisTimer) clearTimeout(analysisTimer);
  analysisTimer = null;
  scorePending.fast = scorePending.full = null;
  const revision = ++analysisRevision;
  pendingAtom = { group, before, heavy, anchor, element, revision };
  updateHistoryButtons();
  analysis.postMessage({ type: 'addLigandAtom', revision, id: group.id, atoms: worldAtoms,
    bonds: heavy.bonds, anchor, element, order: 1, preferred,
    transforms: visibleTransforms() });
}
function changeLigandAtom(group, pickedIndex, element) {
  if (editBusy(group)) return;
  const snapshot = ligandSnapshot(group);
  if (!snapshot) return;
  const { before, heavy } = snapshot;
  const index = heavy.index.get(pickedIndex);
  if (index !== undefined && heavy.atoms[index].element === element) return;
  if (index === undefined || !canChangeAtom(heavy.atoms, heavy.bonds, index, element)) {
    status('Element exceeds available valence.'); return;
  }
  const atoms = heavy.atoms.map((atom, i) => i === index ? { ...atom, element, formalCharge: 0 } : atom);
  const lines = heavy.lines.map((line, i) => i === index ? addedAtomLine(line, i, element) : line);
  const worldAtoms = atoms.map(atom => {
    const point = world(group, atom);
    return { ...atom, x: point.x, y: point.y, z: point.z };
  });
  optimizationPending = true;
  status('');
  if (analysisTimer) clearTimeout(analysisTimer);
  analysisTimer = null;
  scorePending.fast = scorePending.full = null;
  const revision = ++analysisRevision;
  pendingChangedAtom = { group, before, atoms, lines, bonds: heavy.bonds, revision };
  updateHistoryButtons();
  analysis.postMessage({ type: 'changeAtomGeometry', revision, id: group.id, atoms: worldAtoms,
    bonds: heavy.bonds, index,
    transforms: visibleTransforms() });
}
async function completeChangedAtom(data) {
  if (!pendingChangedAtom || data.revision !== pendingChangedAtom.revision ||
      data.id !== pendingChangedAtom.group.id) return;
  const { group, before, atoms, lines, bonds } = pendingChangedAtom;
  pendingChangedAtom = null;
  try {
    if (!Array.isArray(data.positions) || data.positions.length !== atoms.length ||
        !data.positions.every(point => point.length === 3 && point.every(Number.isFinite)))
      throw new Error('Atom geometry could not be relaxed.');
    const inverse = group.component.matrix.clone().invert(), center = new Vector3(...group.center);
    const localAtoms = atoms.map((atom, i) => {
      const point = new Vector3(...data.positions[i]).applyMatrix4(inverse).add(center);
      return { ...atom, x: point.x, y: point.y, z: point.z };
    });
    const after = { ...before, atoms: localAtoms, lines, bonds };
    await applyLigandGraph(group, after);
    recordAction({ type: 'ligandGraph', group, before, after });
    scoreBoth();
  } catch (error) { failEdit(error); }
  finally { optimizationPending = false; updateHistoryButtons(); }
}
function addFragment(group, pickedIndex, preferred = null, fusedEnd = null, kind = editTool,
    repeats = 1, pegSide = null, pegPath = null) {
  if (optimizationPending || loadCount || gesture || group !== editGroup ||
      !ringTemplates[kind] && kind !== 'peg') return;
  const snapshot = ligandSnapshot(group);
  if (!snapshot) return;
  const { before, heavy } = snapshot;
  const anchor = heavy.index.get(pickedIndex);
  const fuseBond = fusedEnd === null ? null : [anchor, heavy.index.get(fusedEnd)];
  if (anchor === undefined || fuseBond && fuseBond[1] === undefined ||
      !fuseBond && !canGrow(heavy.atoms, heavy.bonds, anchor, 1, 'C')) {
    status(fuseBond ? 'Ring cannot fuse to this bond.' : 'Fragment cannot attach to this atom.'); return;
  }
  const atoms = heavy.atoms.map(atom => {
    const point = world(group, atom);
    return { x: point.x, y: point.y, z: point.z, element: atom.element, formalCharge: atom.formalCharge };
  });
  optimizationPending = true;
  status('');
  if (analysisTimer) clearTimeout(analysisTimer);
  analysisTimer = null;
  scorePending.fast = scorePending.full = null;
  const revision = ++analysisRevision;
  pendingFragment = { group, before, heavy, anchor, revision };
  updateHistoryButtons();
  analysis.postMessage({ type: 'addFragment', revision, id: group.id, atoms,
    bonds: heavy.bonds, anchor, fragment: kind, preferred, fuseBond, repeats, pegSide, pegPath,
    transforms: visibleTransforms() });
}
function addedAtomLine(template, index, element) {
  const atomName = `${element[0]}${index + 1}`.slice(0, 4).padEnd(4);
  return template.slice(0, 12) + atomName + template.slice(16, 76).padEnd(76 - 16) +
    element.padStart(2) + template.slice(78);
}
async function completeFragment(data) {
  if (!pendingFragment || data.revision !== pendingFragment.revision || data.id !== pendingFragment.group.id) return;
  const { group, before, heavy, anchor } = pendingFragment;
  pendingFragment = null;
  try {
    const result = data.result;
    if (!result?.atoms?.length || result.atoms.length <= heavy.atoms.length ||
        !result.atoms.every(atom => [atom.x, atom.y, atom.z].every(Number.isFinite)))
      throw new Error('Fragment cannot attach here.');
    const inverse = group.component.matrix.clone().invert(), center = new Vector3(...group.center);
    const local = atom => new Vector3(atom.x, atom.y, atom.z).applyMatrix4(inverse).add(center);
    const added = result.atoms.slice(heavy.atoms.length).map(atom => {
      const point = local(atom);
      return { x: point.x, y: point.y, z: point.z, element: atom.element };
    });
    const base = heavy.atoms.map((atom, i) => {
      const point = local(result.atoms[i]);
      return { ...atom, x: point.x, y: point.y, z: point.z, element: result.atoms[i].element,
        formalCharge: result.atoms[i].formalCharge || 0 };
    });
    const baseLines = heavy.lines.map((line, i) => base[i].element === heavy.atoms[i].element ? line :
      addedAtomLine(line, i, base[i].element));
    const template = heavy.lines[anchor];
    const lines = added.map((atom, i) => addedAtomLine(template, heavy.atoms.length + i, atom.element));
    const after = { ...before, atoms: [...base, ...added],
      lines: [...baseLines, ...lines], bonds: result.bonds };
    await applyLigandGraph(group, after);
    recordAction({ type: 'ligandGraph', group, before, after });
    scoreBoth();
  } catch (error) { failEdit(error); }
  finally { optimizationPending = false; updateHistoryButtons(); }
}
async function completeAddedAtom(data) {
  if (!pendingAtom || data.revision !== pendingAtom.revision || data.id !== pendingAtom.group.id) return;
  const { group, before, heavy, anchor, element } = pendingAtom;
  pendingAtom = null;
  try {
    if (!Array.isArray(data.positions) || data.positions.length !== heavy.atoms.length + 1 ||
        !data.positions.every(point => point.length === 3 && point.every(Number.isFinite)))
      throw new Error('No valid atom position found.');
    const inverse = group.component.matrix.clone().invert(), center = new Vector3(...group.center);
    const localAtoms = data.positions.map(point => {
      const local = new Vector3(...point).applyMatrix4(inverse).add(center);
      return { x: local.x, y: local.y, z: local.z };
    });
    const line = addedAtomLine(heavy.lines[anchor], heavy.atoms.length, element);
    const after = { ...before,
      atoms: [...heavy.atoms.map((atom, i) => ({ ...atom, ...localAtoms[i] })),
        { ...localAtoms.at(-1), element }],
      lines: [...heavy.lines, line], bonds: [...heavy.bonds, [anchor, heavy.atoms.length, 1]] };
    await applyLigandGraph(group, after);
    recordAction({ type: 'ligandGraph', group, before, after });
    scoreBoth();
  } catch (error) { failEdit(error); }
  finally {
    optimizationPending = false;
    updateHistoryButtons();
  }
}
function nextLigandOptimization() {
  if (!ligandOptimization) return;
  while (ligandOptimization.targets.length) {
    const { group, targetId, fixed } = ligandOptimization.targets.shift();
    const input = ligandInput(group);
    if (!input) { ligandOptimization.unavailable++; continue; }
    analysis.postMessage({ type: 'optimizeLigand', revision: ligandOptimization.revision, id: group.id, targetId,
      relaxInternal: group.sourceFormat === 'sdf', fixed,
      ...input, transforms: visibleTransforms() });
    return;
  }
  const { changes, unavailable, pending } = ligandOptimization;
  ligandOptimization = null;
  // A dragged selection that needed no relaxing is still a change.
  for (const [group, before] of pending || [])
    if (!changes.some(change => change.group === group) && groups.includes(group))
      changes.push({ group, before, after: atomSnapshot(group) });
  if (changes.length) recordAction({ type: 'atoms', changes });
  finishOptimization(changes.length > 0, unavailable);
}
function finishOptimization(changed, unavailable = 0) {
  optimizingKey = null;
  optimizationPending = false;
  if (changed) {
    scoreBoth();
  } else {
    if (unavailable) status('Ligand bond data is unavailable.');
    // Starting an optimization drops any score still in flight, so rescore unless the displayed scores were current.
    if (scoresWereCurrent) {
      renderedRevision = analysisRevision;
      renderInterfaces(displayedPairs);
    } else scoreBoth();
  }
  updateHistoryButtons();
}
function scheduleAnalysis(delay = 0, fast = false) {
  ++analysisRevision;
  scorePending[fast ? 'full' : 'fast'] = null;
  if (delay && analysisTimer) return;
  if (analysisTimer) clearTimeout(analysisTimer);
  analysisTimer = setTimeout(() => {
    analysisTimer = null;
    const lane = fast ? 'fast' : 'full';
    scorePending[lane] = { type: 'score', revision: analysisRevision, fast,
      transforms: visibleTransforms() };
    sendPendingScore(lane);
  }, delay);
}
function scoreBoth() {
  if (analysisTimer) clearTimeout(analysisTimer);
  analysisTimer = null;
  const revision = ++analysisRevision;
  const transforms = visibleTransforms();
  scorePending.fast = { type: 'score', revision, fast: true, transforms };
  scorePending.full = { type: 'score', revision, fast: false, transforms };
  sendPendingScore('fast');
  sendPendingScore('full');
}
function sendPendingScore(lane) {
  if (scoreInFlight[lane] || !scorePending[lane]) return;
  scoreInFlight[lane] = true;
  (lane === 'fast' ? liveAnalysis : analysis).postMessage(scorePending[lane]);
  scorePending[lane] = null;
}
function chooseClashSites(pairs) {
  const sites = pairs.flatMap(pair => pair.clashSites || []).sort((a, b) => b.overlap - a.overlap);
  if (sites.length <= CLASH_LIMIT) return sites.map(site => ({ ...site,
    midpoint: site.a.map((value, i) => (value + site.b[i]) * 0.5) }));
  const chosen = [];
  for (const site of sites) {
    if (chosen.length >= CLASH_LIMIT) break;
    const midpoint = site.a.map((value, i) => (value + site.b[i]) * 0.5);
    if (chosen.some(other => other.midpoint.reduce((sum, value, i) => sum + (value - midpoint[i]) ** 2, 0) < 1.5 ** 2)) continue;
    chosen.push({ ...site, midpoint });
  }
  return chosen;
}
function markText(total, noun) {
  const label = total === 1 ? noun : noun === 'clash' ? 'clashes' : 'contacts';
  return `${total} ${label}`;
}
function refreshLigandRows(pairs = displayedPairs) {
  const visible = visibleGroups();
  const visibleIds = new Set(visible.map(group => group.id));
  for (const group of groups) {
    if (group.type !== 'ligand' || !group.ligandValues || !group.optimizeButton) continue;
    const related = pairs.filter(pair => visibleIds.has(pair.a) && visibleIds.has(pair.b) &&
      (pair.a === group.id || pair.b === group.id));
    const contacts = related.reduce((total, pair) => total + pair.contacts, 0);
    const clashes = related.reduce((total, pair) => total + pair.clashes, 0);
    group.ligandValues.textContent = `${markText(contacts, 'contact')} · ${markText(clashes, 'clash')}`;
    const busy = optimizationPending && optimizingKey === `ligand:${group.id}`;
    group.optimizeButton.setAttribute('aria-busy', String(busy));
    group.optimizeButton.classList.toggle('busy', busy);
    if (busy) group.optimizeButton.style.setProperty('--progress', `${Math.round(100 * optimizeProgress)}%`);
    group.optimizeButton.dataset.tooltip = visible.length > 1 ?
      'Optimize · Refine ligand pose against visible objects' : 'Optimize · Relax ligand geometry';
    group.optimizeButton.disabled = group.hidden || optimizationPending || !!gesture || loadCount > 0;
  }
}
function renderInterfaces(pairs) {
  const section = $('interface-section');
  const groupById = new Map(visibleGroups().map(group => [group.id, group]));
  const activePairs = pairs.filter(pair => groupById.has(pair.a) && groupById.has(pair.b));
  const visiblePairs = activePairs.filter(pair => pair.contacts > 0 || pair.clashes > 0);
  const proteinPairs = visiblePairs.filter(pair => groupById.get(pair.a).type === 'protein' && groupById.get(pair.b).type === 'protein');
  section.hidden = !proteinPairs.length;
  $('contact-controls').hidden = !visiblePairs.length;
  $('interfaces').replaceChildren();
  ppiCards.clear();
  if (hoveredPpi && !proteinPairs.some(pair => ppiKey(pair.a, pair.b) === hoveredPpi.key))
    hoverPpi(null, null, null);
  const lines = activePairs.flatMap(pair => pair.lines || []);
  const sites = chooseClashSites(activePairs);
  refreshLigandRows(activePairs);
  for (const pair of proteinPairs) {
    const a = groupById.get(pair.a);
    const b = groupById.get(pair.b);
    if (!a || !b) continue;
    const card = document.createElement('div');
    card.className = 'interface';
    const hoverKey = ppiKey(pair.a, pair.b);
    card.ppiGroups = [a, b];
    card.addEventListener('mouseenter', () => hoverPpi(hoverKey, [a, b], 'sidebar'));
    card.addEventListener('mouseleave', () => {
      if (hoveredPpiSource === 'sidebar' && hoveredPpi?.key === hoverKey) hoverPpi(null, null, null);
    });
    const title = document.createElement('strong');
    title.textContent = `${groupLabel(a)} | ${groupLabel(b)}`;
    title.title = title.textContent;
    const values = document.createElement('span');
    values.textContent = `${markText(pair.contacts, 'contact')} · ${markText(pair.clashes, 'clash')}`;
    values.title = 'The strongest contact of each residue is drawn; hover to show all of them. Dense clashes show representative X marks';
    const header = document.createElement('div');
    header.className = 'interface-head';
    const button = document.createElement('button');
    button.className = 'pair-optimize';
    button.innerHTML = optimizeIcon;
    button.setAttribute('aria-label', 'Optimize');
    const pairKey = `${pair.a}|${pair.b}`;
    const busy = optimizationPending && optimizingKey === pairKey;
    button.setAttribute('aria-busy', String(busy));
    button.classList.toggle('busy', busy);
    if (busy) button.style.setProperty('--progress', `${Math.round(100 * optimizeProgress)}%`);
    button.title = 'Optimize · Refine the rigid-body pose of this protein pair';
    button.disabled = optimizationPending || !!gesture || loadCount > 0 || renderedRevision !== analysisRevision;
    button.addEventListener('click', () => startPairOptimization(pair, a, b));
    header.append(title, button);
    card.append(header, values);
    const pending = pair.bsa === null || gesture && !gesture.preservesInterfaces;
    const estimate = document.createElement('span');
    estimate.textContent = pending ? 'PRODIGY ΔG: …' : Number.isFinite(pair.affinity) ?
      `PRODIGY ΔG: ${pair.affinity.toFixed(1)} kcal/mol` : 'PRODIGY ΔG: unavailable';
    estimate.title = pending ? 'Recalculates when dragging ends' :
      pair.clashes > Math.max(20, pair.contacts * 0.2) ? 'Severely clashed pose; estimate may be unreliable' :
      'Published contact model with approximate browser-side surface areas';
    card.append(estimate);
    if (Number.isFinite(pair.bsa)) {
      const area = document.createElement('span');
      area.textContent = `Buried surface area: ${pair.bsa.toFixed(1)} Å²`;
      area.title = 'Approximate solvent-accessible surface area buried at this interface';
      card.append(area);
    }
    $('interfaces').append(card);
    ppiCards.set(hoverKey, card);
  }
  const inverseById = new Map(displayedTransforms.map(item => [item.id, new Matrix4().fromArray(item.matrix).invert()]));
  overlayLines = lines.flatMap(line => {
    const groupA = groupById.get(line.aGroup), groupB = groupById.get(line.bGroup);
    const inverseA = inverseById.get(line.aGroup), inverseB = inverseById.get(line.bGroup);
    if (!groupA || !groupB || !inverseA || !inverseB) return [];
    return [{ groupA, groupB, kind: line.kind, aResidue: line.aResidue, bResidue: line.bResidue,
      winnowed: line.shown === false, pair: ppiKey(line.aGroup, line.bGroup),
      localA: new Vector3(...line.a).applyMatrix4(inverseA),
      localB: new Vector3(...line.b).applyMatrix4(inverseB) }];
  });
  overlayClashes = sites.flatMap(site => {
    const groupA = groupById.get(site.aGroup), groupB = groupById.get(site.bGroup);
    const inverseA = inverseById.get(site.aGroup), inverseB = inverseById.get(site.bGroup);
    if (!groupA || !groupB || !inverseA || !inverseB) return [];
    return [{ groupA, groupB, aResidue: site.aResidue, bResidue: site.bResidue, limit: site.limit,
      localA: new Vector3(...site.a).applyMatrix4(inverseA),
      localB: new Vector3(...site.b).applyMatrix4(inverseB) }];
  });
  while (clashMarkers.length < overlayClashes.length) {
    const marker = document.createElement('span');
    marker.className = 'clash-marker';
    marker.textContent = '×';
    const label = document.createElement('span');
    label.className = 'clash-distance';
    label.hidden = true;
    marker.append(label);
    marker.distanceLabel = label;
    marker.hidden = true;
    $('clash-markers').append(marker);
    clashMarkers.push(marker);
  }
  sizeContactGeometry(overlayLines.length);
  overlayLines.forEach((line, i) => {
    const { on, period, width } = contactStyles[line.kind].mark;
    line.mark = i;
    contactDashData.set([on, period, width], i * 3);
  });
  contactGeometry.attributes.instanceDash.needsUpdate = true;
  contactMesh.material.opacity = overlayLines.length > 700 ? 0.5 : overlayLines.length > 250 ? 0.67 : 0.9;
  for (const line of overlayLines) setContactColor(line, new Color(contactColors[line.kind]).convertLinearToSRGB());
  contactGeometry.attributes.instanceColorStart.data.needsUpdate = true;
  const residuesByGroup = new Map();
  for (const line of [...overlayLines, ...overlayClashes]) {
    for (const [group, residue] of [[line.groupA, line.aResidue], [line.groupB, line.bResidue]]) {
      if (!residuesByGroup.has(group.id)) residuesByGroup.set(group.id, new Set());
      residuesByGroup.get(group.id).add(residue);
    }
  }
  stickOwners.length = 0;
  function addStick(group, bond, from, to, element) {
    stickMesh.setColorAt(stickOwners.length, stickColor(group, element));
    stickOwners.push({ group, bond, from, to, element });
  }
  for (const group of groups) for (const residue of residuesByGroup.get(group.id) || []) for (const bond of group.bondsByResidue.get(residue) || []) {
    const split = (heteroColors[bond.a.element] || '') !== (heteroColors[bond.b.element] || '');
    if (stickOwners.length + (split ? 2 : 1) > STICK_LIMIT) continue;
    if (split) {
      addStick(group, bond, 0, 0.5, bond.a.element);
      addStick(group, bond, 0.5, 1, bond.b.element);
    } else addStick(group, bond, 0, 1, bond.a.element);
  }
  stickMesh.count = stickOwners.length;
  if (stickMesh.instanceColor) stickMesh.instanceColor.needsUpdate = true;
  updateOverlayPositions();
  updatePpiHoverStyles();
}
function makeBonds(group) {
  const residues = new Map();
  for (const atom of group.atoms) {
    if (atom.element === 'H' || atom.element === 'D') continue;
    if (!residues.has(atom.residue)) residues.set(atom.residue, []);
    residues.get(atom.residue).push(atom);
  }
  const bonds = [];
  for (const [residue, atoms] of residues) for (let i = 0; i < atoms.length; i++) for (let j = i + 1; j < atoms.length; j++) {
    const a = atoms[i], b = atoms[j];
    const d2 = (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2;
    if (d2 > 0.6 ** 2 && d2 < 1.95 ** 2) bonds.push({ residue, a, b });
  }
  return bonds;
}
function handleAnalysisMessage(event) {
  const data = event.data;
  if (data.type === 'addLigandAtom') { void completeAddedAtom(data); return; }
  if (data.type === 'addFragment') { void completeFragment(data); return; }
  if (data.type === 'changeAtomGeometry') { void completeChangedAtom(data); return; }
  if (data.type === 'joinLigands') { void completeJoinedLigands(data); return; }
  if (data.type === 'bridgePeg') { void completePegBridge(data); return; }
  if (data.type === 'placeFragment') { void completePlacedFragment(data); return; }
  if (data.type === 'closeRing') { void completeRing(data); return; }
  if (data.type === 'editBondOrder') { void completeBondOrder(data); return; }
  if (data.type === 'score') {
    const lane = data.fast ? 'fast' : 'full';
    scoreInFlight[lane] = false;
    sendPendingScore(lane);
  }
  if (data.type === 'score' && (data.revision === analysisRevision ||
      data.fast && gesture && data.revision > renderedRevision && data.revision < analysisRevision) &&
      (!data.fast || data.revision !== fullRevision)) {
    if (!data.fast) fullRevision = data.revision;
    renderedRevision = data.revision;
    displayedPairs = data.pairs;
    displayedTransforms = data.transforms;
    renderInterfaces(displayedPairs);
  }
  if (data.type === 'optimizeLigand') {
    if (!ligandOptimization || data.revision !== ligandOptimization.revision) return;
    const group = groups.find(item => item.id === data.id);
    if (group && data.result?.positions?.length === group.atoms.length &&
        data.result.positions.every(point => point.length === 3 && point.every(Number.isFinite)) &&
        data.result.positions.some((point, i) => {
          const original = world(group, group.atoms[i]);
          return point.some((value, axis) => Math.abs(value - original.getComponent(axis)) > 1e-4);
        })) {
      const before = ligandOptimization.pending?.get(group) || atomSnapshot(group);
      applyAtomSnapshot(group, ligandWorldSnapshot(data.result.positions));
      ligandOptimization.changes.push({ group, before, after: atomSnapshot(group) });
    }
    nextLigandOptimization();
  }
  if (data.type === 'optimizeProgress') {
    if (optimizationPending && optimizingKey && data.revision === analysisRevision)
      setOptimizeProgress(data.fraction);
    return;
  }
  if (data.type === 'optimizePpi') {
    if (!optimizationPending || gesture) return;
    if (data.revision !== analysisRevision) {
      // The view changed during optimization; drop the stale reply but release the lock.
      if (optimizingKey) finishOptimization(true);
      return;
    }
    const before = [], after = [];
    for (const result of data.transforms || []) {
      const group = groups.find(item => item.id === result.id);
      if (!group) continue;
      before.push({ group, state: transform(group) });
      applyTransform(group, result.state);
      // NGL's structure pivot offsets the matrix translation after rotation.
      const actual = group.component.matrix.elements;
      for (let axis = 0; axis < 3; axis++)
        group.component.position.setComponent(axis,
          group.component.position.getComponent(axis) + result.state.position[axis] - actual[12 + axis]);
      group.component.updateMatrix();
      after.push({ group, state: transform(group) });
    }
    updateOverlayPositions();
    if (before.length) record(before, after);
    finishOptimization(before.length > 0);
  }
}
analysis.onmessage = handleAnalysisMessage;
liveAnalysis.onmessage = handleAnalysisMessage;
function analysisError() {
  scoreInFlight.fast = scoreInFlight.full = false;
  scorePending.fast = scorePending.full = null;
  optimizationPending = false;
  ligandOptimization = null;
  pendingAtom = pendingChangedAtom = pendingRing = pendingBond = pendingFragment = pendingJoin = pendingPegBridge = pendingPlacedFragment = null;
  optimizingKey = null;
  renderInterfaces(displayedPairs);
  updateHistoryButtons();
  status('Interface analysis stopped. Reload the page.');
}
analysis.onerror = analysisError;
liveAnalysis.onerror = analysisError;
function updateLocalBounds(group) {
  const min = [Infinity, Infinity, Infinity], max = [-Infinity, -Infinity, -Infinity];
  const visibleAtoms = group.type === 'ligand' ? group.atoms.filter(atom => atom.element !== 'H' && atom.element !== 'D') : group.atoms;
  for (const atom of visibleAtoms.length ? visibleAtoms : group.atoms) for (let axis = 0; axis < 3; axis++) {
    const value = atom[['x', 'y', 'z'][axis]] - group.center[axis];
    min[axis] = Math.min(min[axis], value);
    max[axis] = Math.max(max[axis], value);
  }
  group.localBounds = { min, max };
}
function renderGroups() {
  if (editGroup && (!groups.includes(editGroup) || editGroup.hidden)) {
    editGroup = null;
    drawMode = true;
    showEditPreview(null);
  }
  const editing = !!editGroup || drawMode;
  $('move-mode').classList.toggle('active', !editing && !selectionMode);
  $('move-mode').setAttribute('aria-pressed', String(!editing && !selectionMode));
  for (const mode of ['lasso', 'box']) {
    $(`${mode}-mode`).classList.toggle('active', selectionMode === mode);
    $(`${mode}-mode`).setAttribute('aria-pressed', String(selectionMode === mode));
  }
  hideTooltip();
  $('groups').replaceChildren();
  for (const group of groups) {
    if (group.type === 'ligand') scheduleMoleculeName(group);
    const row = document.createElement('div');
    row.className = 'group' + (group.hidden ? ' is-hidden' : '') + (selected.has(group) ? ' selected' : '');
    row.dataset.type = group.type;
    row.classList.toggle('hovered', !editGroup && !drawMode && isHoveredGroup(group));
    row.addEventListener('mouseenter', () => {
      if (group.hidden) return;
      if (hoveredPpi) hoverPpi(null, null, null);
      hoverGroup(group);
    });
    row.addEventListener('mouseleave', () => hoverGroup(null));
    row.addEventListener('click', event => {
      if (event.target.closest('.group-icon, .pair-optimize, .group-rename') ||
          group.hidden || loadCount || gesture || optimizationPending) return;
      if (editing) { if (group.type === 'ligand') startEditing(group); }
      else selectGroup(group, event.shiftKey);
    });
    group.row = row;
    const badge = document.createElement('button');
    badge.className = 'badge ' + group.type;
    badge.type = 'button';
    badge.textContent = group.type === 'protein' ? 'P' : 'L';
    badge.title = editing ? `Edit ${group.name}` :
      `Select ${group.name} · Shift-click to add or remove`;
    badge.setAttribute('aria-label', badge.title);
    badge.setAttribute('aria-pressed', String(selected.has(group)));
    badge.disabled = group.hidden || loadCount > 0 || !!gesture || optimizationPending ||
      editing && group.type !== 'ligand';
    const label = document.createElement('button');
    label.className = 'group-label';
    label.textContent = groupLabel(group);
    label.title = editing ? `Rename ${group.name}` :
      `Select ${group.name} · Shift-click to add or remove · Double-click to rename`;
    label.setAttribute('aria-label', label.title);
    label.disabled = loadCount > 0 || !!gesture || optimizationPending;
    const startRename = () => {
      if (loadCount || gesture || optimizationPending) return;
      const input = document.createElement('input');
      input.className = 'group-rename';
      input.type = 'text';
      input.maxLength = 80;
      input.value = group.name;
      input.setAttribute('aria-label', 'Rename ' + group.name);
      label.replaceWith(input);
      input.focus();
      input.select();
      let canceled = false;
      input.addEventListener('keydown', event => {
        if (event.key === 'Enter') input.blur();
        else if (event.key === 'Escape') { canceled = true; input.blur(); }
      });
      input.addEventListener('blur', () => {
        if (!canceled && renameGroup(group, input.value)) return;
        renderGroups();
      }, { once: true });
    };
    label.addEventListener('click', event => {
      if (!editing) return;
      event.stopPropagation();
      startRename();
    });
    label.addEventListener('dblclick', event => {
      event.stopPropagation();
      if (!editing) startRename();
    });
    const visibility = document.createElement('button');
    visibility.className = 'group-icon group-visibility';
    visibility.type = 'button';
    visibility.title = (group.hidden ? 'Show ' : 'Hide ') + group.name;
    visibility.setAttribute('aria-label', visibility.title);
    visibility.setAttribute('aria-pressed', String(!group.hidden));
    visibility.disabled = loadCount > 0 || !!gesture || optimizationPending;
    visibility.innerHTML = group.hidden ?
      '<svg viewBox="0 0 20 20" aria-hidden="true"><path d="M3 3l14 14M8.6 5.2A8.4 8.4 0 0 1 10 5c4.6 0 7.5 5 7.5 5a11.4 11.4 0 0 1-2.1 2.6M5.5 6.5C3.6 8 2.5 10 2.5 10S5.4 15 10 15c.9 0 1.7-.2 2.5-.5"/></svg>' :
      '<svg viewBox="0 0 20 20" aria-hidden="true"><path d="M2.5 10S5.4 5 10 5s7.5 5 7.5 5-2.9 5-7.5 5-7.5-5-7.5-5Z"/><circle cx="10" cy="10" r="2.2"/></svg>';
    visibility.addEventListener('click', () => toggleVisibility(group));
    row.append(badge, label, visibility);
    if (group.type === 'ligand') {
      const infoButton = document.createElement('button');
      infoButton.className = 'group-icon group-info-button';
      infoButton.type = 'button';
      infoButton.title = `Info · Atom details, PubChem properties, Wikipedia link for ${group.name}`;
      infoButton.setAttribute('aria-label', infoButton.title);
      infoButton.setAttribute('aria-expanded', String(openInfoGroup === group));
      infoButton.innerHTML = '<svg viewBox="0 0 20 20" aria-hidden="true"><circle cx="10" cy="10" r="7.5"/><path d="M10 9v5M10 6h.01"/></svg>';
      infoButton.addEventListener('click', () => {
        openInfoGroup = openInfoGroup === group ? null : group;
        renderGroups();
      });
      row.append(infoButton);
      const exportButton = document.createElement('button');
      exportButton.className = 'group-icon group-export';
      exportButton.type = 'button';
      exportButton.title = 'Export ' + group.name + ' as SDF';
      exportButton.setAttribute('aria-label', exportButton.title);
      exportButton.innerHTML = '<svg viewBox="0 0 20 20" aria-hidden="true"><path d="M10 2v10m0 0-3-3m3 3 3-3M3 13v4h14v-4"/></svg>';
      exportButton.disabled = loadCount > 0 || !!gesture || optimizationPending;
      exportButton.addEventListener('click', () => exportLigand(group));
      row.append(exportButton);
    }
    const remove = document.createElement('button');
    remove.className = 'group-icon group-delete';
    remove.type = 'button';
    remove.title = 'Delete ' + group.name;
    remove.setAttribute('aria-label', 'Delete ' + group.name);
    remove.innerHTML = '<svg viewBox="0 0 20 20" aria-hidden="true"><path d="M4 5h12M7 5V3h6v2M6 7l1 10h6l1-10M9 9v5M11 9v5"/></svg>';
    remove.disabled = loadCount > 0 || !!gesture || optimizationPending;
    remove.addEventListener('click', () => {
      if (loadCount || gesture || optimizationPending) return;
      const state = removeGroup(group);
      if (state) recordAction({ type: 'delete', group, ...state });
    });
    row.append(remove);
    if (group.type === 'ligand') {
      const details = document.createElement('div');
      details.className = 'group-ligand-info';
      const values = document.createElement('span');
      values.title = 'The strongest contact of each residue is drawn; hover to show all of them. Dense clashes show representative X marks';
      const button = document.createElement('button');
      button.className = 'pair-optimize';
      button.innerHTML = optimizeIcon;
      button.setAttribute('aria-label', 'Optimize');
      button.dataset.tooltip = 'Optimize ligand';
      button.addEventListener('click', () => startLigandOptimization(group));
      details.append(values, button);
      row.append(details);
      group.ligandValues = values;
      group.optimizeButton = button;
      if (openInfoGroup === group) {
        const panel = document.createElement('div');
        panel.className = 'molecule-info';
        row.append(panel);
        // The panel is attached before the promise resolves.
        queueMicrotask(() => { if (panel.isConnected) renderMoleculeInfo(group, panel); });
      }
    }
    $('groups').append(row);
  }
  refreshLigandRows();
  updatePointerCursor();
  $('viewport').title = !editing ?
    'Click to select, Shift-click to add · Left drag rotates · Right, Ctrl or Shift drag translates' :
    editTool === 'erase' ? 'Click highlighted atom or bond to erase' :
      editTool === 'peg' ? 'Draw a freehand PEG chain · Release on an atom to connect · Click empty canvas for one unit' :
      ringTemplates[editTool] ? 'Drag from atom to attach ring · Click bond to fuse · Click empty canvas to place ring' :
        editTool === 'bond' ? 'Click bond to cycle order · Click atom to add carbon · Click or drag empty canvas to draw ethane' :
        'Click atom to change it · Drag from atom to add or connect · Click empty canvas to place';
  document.querySelectorAll('.edit-toolbar button, #erase-mode').forEach(button => {
    const active = editing && (button.dataset.element === editTool || button.dataset.fragment === editTool ||
      button.dataset.tool === editTool || button.id === 'erase-mode' && editTool === 'erase');
    button.classList.toggle('active', active);
    button.setAttribute('aria-pressed', String(active));
    button.disabled = loadCount > 0 || optimizationPending;
  });
  showEditPreview(null);
}
function waitForViewer() {
  return new Promise((resolve, reject) => {
    const timer = setTimeout(() => reject(new Error('Viewer build timed out.')), 15000);
    stage.tasks.onZeroOnce(() => { clearTimeout(timer); stage.viewer.render(); resolve(); });
  });
}
async function mountGroup(group, add = true) {
  if (group.nglStructure) {
    const atoms = group.nglStructure.atomStore;
    for (let i = 0; i < atoms.count; i++) {
      atoms.x[i] -= group.center[0]; atoms.y[i] -= group.center[1]; atoms.z[i] -= group.center[2];
    }
    group.nglStructure.refreshPosition();
    group.component = stage.addComponentFromObject(group.nglStructure);
  } else {
    group.component = await stage.loadFile(new Blob([centeredPdb(group)], { type: 'text/plain' }), { ext: 'pdb', defaultRepresentation: false });
  }
  try {
    group.component.setPosition(group.center);
    if (group.trace) {
      group.baseColor = chainColors[group.paletteSlot].trace;
      group.representation = group.component.addRepresentation('tube', { color: group.baseColor, quality: 'medium', radiusType: 'size', radius: 0.18, radiusScale: 1 });
      const trace = group.atoms.filter(atom => atom.atomName === 'CA' || atom.atomName === 'P' || atom.atomName === "C4'");
      group.fitAtoms = trace.length ? trace : group.atoms;
    } else {
      group.baseColor = ligandColors;
      const heavy = group.type === 'ligand' ? group.atoms.filter(atom => atom.element !== 'H' && atom.element !== 'D') : [];
      const bonded = group.component.structure.bondStore.count > 0;
      const style = group.type === 'ligand' ?
        { radiusType: 'size', radius: bonded ? 0.25 : 0.45, aspectRatio: 1 } :
        { scale: bonded ? 0.55 : 0.1, aspectRatio: 1.8 };
      group.representation = group.component.addRepresentation(group.type === 'ligand' && bonded ? 'licorice' : 'ball+stick',
        { colorScheme: ligandColors, sele: heavy.length ? 'not _H' : '',
          multipleBond: 'symmetric', ...style });
      group.fitAtoms = heavy.length ? heavy : group.atoms;
    }
    if (add) groups.push(group);
    colorGroup(group);
  } catch (error) {
    stage.removeComponent(group.component);
    throw error;
  }
}
function separateNewSource(existing, added) {
  if (!existing.length || !added.length) return;
  const orientation = viewOrientation();
  const right = new Vector3(1, 0, 0).applyQuaternion(orientation);
  function extent(items) {
    let min = Infinity, max = -Infinity;
    const point = new Vector3();
    for (const group of items) for (const atom of group.atoms) {
      const position = world(group, atom, point).dot(right);
      min = Math.min(min, position);
      max = Math.max(max, position);
    }
    return { min, max };
  }
  const old = extent(existing), incoming = extent(added), gap = 8;
  if (incoming.min >= old.max + gap || incoming.max <= old.min - gap) return;
  const shift = old.max + gap - incoming.min;
  for (const group of added) {
    group.component.position.addScaledVector(right, shift);
    group.component.updateMatrix();
  }
}
async function addStructure(text, name, format = 'pdb', fit = true, placeApart = false) {
  if (format === 'sdf' && text.split('$$$$').filter(record => record.trim()).length > 1)
    throw new Error('Only one molecule per structure is supported.');
  const existingNames = new Set(groups.map(group => group.sourceName));
  let sourceName = name, copy = 2;
  while (existingNames.has(sourceName)) sourceName = `${name} ${copy++}`;
  let structure = null;
  if (format !== 'pdb') {
    structure = await NGL.autoLoad(new Blob([text], { type: 'text/plain' }),
      { ext: format, firstModelOnly: true });
    text = new NGL.PdbWriter(structure).getData();
  }
  const parsed = parsePdb(text, sourceName);
  if (!parsed.length) throw new Error('No atoms found.');
  if (format === 'sdf') parsed[0].nglStructure = structure;
  const source = ++sourceCount;
  const existing = [...groups];
  const added = [];
  try {
    for (const group of parsed) {
      if (group.type === 'ligand') {
        if (format !== 'sdf') group.name = `${sourceName} · ${group.name}`;
        else if (name === 'Molecule') {
          group.name = nextMoleculeName(groups);
          group.drawnNumber = Number(group.name.slice('molecule '.length));
        } else group.name = sourceName.replace(/\.sdf\b/i, '');
      }
      group.source = source;
      group.sourceFormat = format;
      // Each chain takes the hue the fewest chains on screen are using.
      if (group.type === 'protein') {
        const uses = chainColors.map((_, slot) => groups.filter(other => other.type === 'protein' && other.paletteSlot === slot).length);
        group.paletteSlot = uses.indexOf(Math.min(...uses));
      }
      group.id = ++groupId;
      group.hidden = false;
      group.center = [0, 0, 0];
      for (const atom of group.atoms) {
        group.center[0] += atom.x; group.center[1] += atom.y; group.center[2] += atom.z;
      }
      group.center = group.center.map(value => value / group.atoms.length);
      updateLocalBounds(group);
      group.trace = group.type === 'protein' && new Set(group.atoms.map(atom => atom.residue)).size >= 4;
      group.bondsByResidue = new Map();
      for (const bond of group.trace ? makeBonds(group) : []) {
        if (!group.bondsByResidue.has(bond.residue)) group.bondsByResidue.set(bond.residue, []);
        group.bondsByResidue.get(bond.residue).push(bond);
      }
      await mountGroup(group);
      rememberStereo(group);
      if (group.type === 'ligand' && format !== 'sdf') {
        group.ccdId = group.atoms[0].line.slice(17, 20).trim().toUpperCase();
        group.ccdKey = moleculeKey(ligandGraph(group));
      }
      added.push(group);
    }
    await waitForViewer();
    if (placeApart) separateNewSource(existing, added);
  } catch (error) {
    for (const group of added) {
      groups.splice(groups.indexOf(group), 1);
      stage.removeComponent(group.component);
    }
    renderGroups();
    throw error;
  }
  renderGroups();
  if (fit) fitView();
  stage.viewer.requestRender();
  for (const group of added) {
    syncWorkerModel(group);
  }
  scheduleAnalysis();
  setTimeout(() => {
    for (const group of added) if (group.type === 'protein' && groups.includes(group)) {
      group.component.addRepresentation('surface', {
        sele: 'not _H', color: chainColors[group.paletteSlot].surface, opacity: 0.25, side: 'front', roughness: 0.85,
        depthWrite: false,
        surfaceType: 'av', scaleFactor: 1.5, smooth: 0, useWorker: true, disablePicking: true
      });
    }
  }, 0);
  return added;
}
function queueLoad(work) {
  if (isLocked()) return;
  stopEditing();
  loadCount++;
  updateHistoryButtons();
  loadQueue = loadQueue.then(async () => {
    status('Loading…');
    await work();
    status('');
  }).catch(error => status(error.message)).finally(() => {
    loadCount--;
    updateHistoryButtons();
  });
  return loadQueue;
}
function projectedBounds() {
  let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
  const scale = stage.viewerControls.getCanvasScaleFactor();
  for (const group of visibleGroups()) {
    const atoms = group.fitAtoms;
    const stride = Math.max(1, Math.ceil(atoms.length / 3000));
    const pad = (group.type === 'ligand' ? 1.6 : 0.35) / scale;
    for (let i = 0; i < atoms.length; i += stride) {
      const point = stage.viewerControls.getPositionOnCanvas(world(group, atoms[i]));
      if (!Number.isFinite(point.x) || !Number.isFinite(point.y)) continue;
      minX = Math.min(minX, point.x - pad); minY = Math.min(minY, point.y - pad);
      maxX = Math.max(maxX, point.x + pad); maxY = Math.max(maxY, point.y + pad);
    }
  }
  return Number.isFinite(minX) ? { minX, minY, maxX, maxY } : null;
}
function fitView() {
  if (!visibleGroups().length) return;
  const controls = stage.viewerControls;
  const width = $('viewport').clientWidth, height = $('viewport').clientHeight;
  if (!width || !height) return;
  const min = new Vector3(Infinity, Infinity, Infinity), max = new Vector3(-Infinity, -Infinity, -Infinity);
  for (const group of visibleGroups()) {
    const atoms = group.fitAtoms, stride = Math.max(1, Math.ceil(atoms.length / 3000));
    for (let i = 0; i < atoms.length; i += stride) {
      const point = world(group, atoms[i]);
      min.min(point); max.max(point);
    }
  }
  controls.center(min.clone().add(max).multiplyScalar(0.5));
  controls.distance(Math.max(15, min.distanceTo(max) * 1.5));
  for (let i = 0; i < 3; i++) {
    stage.viewer.camera.updateMatrixWorld();
    const box = projectedBounds();
    if (!box) break;
    const ratio = Math.max((box.maxX - box.minX) / (width * 0.84), (box.maxY - box.minY) / (height * 0.84));
    if (!Number.isFinite(ratio) || ratio <= 0) break;
    controls.distance(controls.getCameraDistance() * ratio);
  }
  for (let i = 0; i < 3; i++) {
    stage.viewer.camera.updateMatrixWorld();
    const box = projectedBounds();
    if (!box) break;
    const dx = width / 2 - (box.minX + box.maxX) / 2;
    const dy = height / 2 - (box.minY + box.maxY) / 2;
    if (Math.abs(dx) + Math.abs(dy) < 1) break;
    const orientation = viewOrientation(controls);
    const scale = controls.getCanvasScaleFactor();
    controls.translate(new Vector3(1, 0, 0).applyQuaternion(orientation).multiplyScalar(dx * scale)
      .add(new Vector3(0, 1, 0).applyQuaternion(orientation).multiplyScalar(dy * scale)));
  }
}
function recordAction(action) {
  history.splice(historyIndex);
  history.push(action);
  historyIndex = history.length;
  updateHistoryButtons();
}
function record(before, after, preservesInterfaces = false) {
  recordAction({ type: 'transform', before, after, preservesInterfaces });
}
function applyVisibility(group, state) {
  if (!groups.includes(group)) return;
  if (state && selected.has(group)) selectGroups([...selected].filter(item => item !== group));
  if (state && atomSelection.delete(group)) updateAtomMarks();
  group.hidden = state;
  if (selectionMode && !visibleGroups().length) stopSelection(false);
  if (state && hovered === group) hoverGroup(null);
  group.component.setVisibility(!state);
  colorGroup(group);
  renderGroups();
  renderInterfaces(displayedPairs);
  scheduleAnalysis();
  updateHistoryButtons();
}
function toggleVisibility(group) {
  if (loadCount || gesture || optimizationPending) return;
  const before = group.hidden, after = !before;
  applyVisibility(group, after);
  recordAction({ type: 'visibility', group, before, after });
}
const isLocked = () => loadCount > 0 || !!gesture || optimizationPending;
function updateHistoryButtons() {
  const locked = isLocked();
  $('undo').disabled = locked || historyIndex === 0;
  $('redo').disabled = locked || historyIndex === history.length;
  $('fit').disabled = locked || visibleGroups().length === 0;
  $('move-mode').disabled = locked;
  $('lasso-mode').disabled = locked || visibleGroups().length === 0;
  $('box-mode').disabled = locked || visibleGroups().length === 0;
  $('upload').disabled = locked;
  $('export-pdb').disabled = locked || visibleGroups().length === 0;
  document.querySelectorAll('.edit-toolbar button, #erase-mode').forEach(button => {
    button.disabled = locked;
  });
  const editing = !!editGroup || drawMode;
  document.querySelectorAll('.group-icon, .group-label, .group-rename, .badge').forEach(button => {
    const row = button.closest('.group');
    const badge = button.classList.contains('badge');
    button.disabled = locked ||
      badge && editing && row.dataset.type !== 'ligand' ||
      badge && row.classList.contains('is-hidden');
  });
  refreshLigandRows();
}
function removeGroup(group) {
  const index = groups.indexOf(group);
  if (index < 0) return null;
  if (editPreview?.group === group) showEditPreview(null);
  if (hovered === group) hoverGroup(null);
  if (selected.has(group)) selectGroups([...selected].filter(item => item !== group));
  groups.splice(index, 1);
  if (atomSelection.delete(group)) updateAtomMarks();
  if (selectionMode && !visibleGroups().length) stopSelection(false);
  group.component.setVisibility(false);
  group.row = null;
  renderGroups();
  renderInterfaces(displayedPairs);
  scheduleAnalysis();
  stage.viewer.requestRender();
  return { index };
}
function restoreGroup(action) {
  if (groups.includes(action.group)) return;
  groups.splice(Math.min(action.index, groups.length), 0, action.group);
  action.group.component.setVisibility(!action.group.hidden);
  colorGroup(action.group);
  renderGroups();
  renderInterfaces(displayedPairs);
  scheduleAnalysis();
  stage.viewer.requestRender();
}
async function deleteSelectedAtoms() {
  if (editGroup || drawMode || loadCount || gesture || optimizationPending || !atomSelection.size) return;
  const targets = [...atomSelection].map(([group, indices]) => [group, [...indices]]);
  selectAtoms(new Map());
  for (const [group, indices] of targets) {
    if (!groups.includes(group)) continue;
    const snapshot = ligandSnapshot(group);
    if (!snapshot) continue;
    const { before, heavy } = snapshot;
    const parts = removeAtomsComponents(heavy, indices.map(i => heavy.index.get(i)).filter(i => i !== undefined));
    if (parts) await applyRemovedLigandGraph(group, before, parts);
  }
}
function deleteSelectedGroups() {
  if (!selected.size || editGroup || drawMode || loadCount || gesture || optimizationPending) return;
  const children = [...selected].filter(group => groups.includes(group))
    .sort((a, b) => groups.indexOf(a) - groups.indexOf(b))
    .map(group => ({ group, ...removeGroup(group) }));
  if (children.length) recordAction({ type: 'deleteSelection', children });
}
function restore(entries, preservesInterfaces = false) {
  for (const entry of entries) applyTransform(entry.group, entry.state);
  updateOverlayPositions();
  if (!preservesInterfaces || entries.length !== visibleGroups().length || entries.some(entry => !groups.includes(entry.group)))
    scheduleAnalysis();
}
function restoreAtoms(changes, side) {
  for (const entry of changes) applyAtomSnapshot(entry.group, entry[side]);
  displayedPairs = [];
  renderInterfaces(displayedPairs);
  scoreBoth();
}
// Re-applies a ligand graph for undo/redo; `rollback` undoes the history move if applying fails.
function restoreAsync(group, graph, rollback, finish = () => {}) {
  optimizationPending = true;
  updateHistoryButtons();
  void applyLigandGraph(group, graph).then(() => {
    finish();
    displayedPairs = [];
    renderInterfaces(displayedPairs);
    scoreBoth();
  }).catch(error => {
    historyIndex += rollback;
    status(error.message);
  }).finally(() => {
    optimizationPending = false;
    updateHistoryButtons();
  });
}
const restoreLigandGraph = (action, side, rollback) => restoreAsync(action.group, action[side], rollback);
function restoreSplitLigand(action, side, rollback) {
  restoreAsync(action.group, action[side], rollback, () => {
    if (side === 'before') for (const child of [...action.children].reverse())
      Object.assign(child, removeGroup(child.group));
    else for (const child of action.children) restoreGroup(child);
  });
}
function restoreJoinedLigands(action, side, rollback) {
  restoreAsync(action.a, side === 'before' ? action.beforeA : action.afterA, rollback, () => {
    if (side === 'before') restoreGroup({ group: action.b, index: action.index });
    else Object.assign(action, removeGroup(action.b));
  });
}
function undo() {
  if (!historyIndex || loadCount || gesture || optimizationPending) return;
  if (atomSelection.size) selectAtoms(new Map());
  const action = history[--historyIndex];
  if (action.type === 'delete') restoreGroup(action);
  else if (action.type === 'deleteSelection')
    for (const child of [...action.children].reverse()) restoreGroup(child);
  else if (action.type === 'create') Object.assign(action, removeGroup(action.group));
  else if (action.type === 'rename') {
    action.group.name = action.before;
    action.group.renamed = action.beforeRenamed;
    renderGroups();
  }
  else if (action.type === 'visibility') applyVisibility(action.group, action.before);
  else if (action.type === 'atoms') restoreAtoms(action.changes, 'before');
  else if (action.type === 'ligandGraph') restoreLigandGraph(action, 'before', 1);
  else if (action.type === 'splitLigand') restoreSplitLigand(action, 'before', 1);
  else if (action.type === 'joinLigands') restoreJoinedLigands(action, 'before', 1);
  else restore(action.before, action.preservesInterfaces);
  updateHistoryButtons();
}
function redo() {
  if (historyIndex === history.length || loadCount || gesture || optimizationPending) return;
  if (atomSelection.size) selectAtoms(new Map());
  const action = history[historyIndex++];
  if (action.type === 'delete') Object.assign(action, removeGroup(action.group));
  else if (action.type === 'deleteSelection')
    for (const child of action.children) Object.assign(child, removeGroup(child.group));
  else if (action.type === 'create') restoreGroup(action);
  else if (action.type === 'rename') {
    action.group.name = action.after;
    action.group.renamed = true;
    renderGroups();
  }
  else if (action.type === 'visibility') applyVisibility(action.group, action.after);
  else if (action.type === 'atoms') restoreAtoms(action.changes, 'after');
  else if (action.type === 'ligandGraph') restoreLigandGraph(action, 'after', -1);
  else if (action.type === 'splitLigand') restoreSplitLigand(action, 'after', -1);
  else if (action.type === 'joinLigands') restoreJoinedLigands(action, 'after', -1);
  else restore(action.after, action.preservesInterfaces);
  updateHistoryButtons();
}

function groupCentroid(group) {
  const center = new Vector3();
  if (group.type === 'ligand') {
    for (const atom of group.fitAtoms)
      center.add(new Vector3(atom.x - group.center[0], atom.y - group.center[1], atom.z - group.center[2]));
    center.divideScalar(group.fitAtoms.length);
  }
  return center.applyMatrix4(group.component.matrix);
}
function beginAtomGesture(kind, x, y) {
  const atomEntries = [...atomSelection].map(([group, indices]) => ({ group, indices: [...indices],
    start: group.atoms.map(atom => world(group, atom)), before: atomSnapshot(group) }));
  const pivot = new Vector3();
  let count = 0;
  for (const entry of atomEntries) for (const index of entry.indices) { pivot.add(entry.start[index]); count++; }
  pivot.divideScalar(count);
  gesture = { kind, entries: [], atomEntries, pivot, x, y, orientation: viewOrientation(),
    preservesInterfaces: false, moved: false };
  updateHistoryButtons();
  document.querySelectorAll('.pair-optimize').forEach(button => { button.disabled = true; });
  hoverGroup(null);
  updatePointerCursor();
  return true;
}
// Releasing a dragged atom selection pins it and relaxes the rest of its molecule around it.
function finishAtomGesture(g) {
  const revision = beginOptimization(`ligand:${g.atomEntries[0].group.id}`);
  ligandOptimization = { revision, changes: [], unavailable: 0,
    pending: new Map(g.atomEntries.map(entry => [entry.group, entry.before])),
    targets: g.atomEntries.map(entry => ({ group: entry.group, targetId: null, fixed: entry.indices })) };
  nextLigandOptimization();
}
function beginGesture(kind, x, y, group, atomMode = false) {
  if (loadCount || optimizationPending || editGroup || drawMode || !groups.includes(group) || group.hidden) return false;
  if (atomMode && atomSelection.size) return beginAtomGesture(kind, x, y);
  if (!selected.has(group)) selectGroup(group);
  const entries = [...selected].map(item => ({ group: item, before: transform(item),
    localCenter: item.component.getCenterUntransformed().clone(),
    worldCenter: item.component.getCenter().clone() }));
  const pivot = entries.reduce((center, entry) => center.add(groupCentroid(entry.group)), new Vector3())
    .divideScalar(entries.length);
  const orientation = viewOrientation();
  gesture = { kind, entries, pivot, x, y, orientation,
    preservesInterfaces: entries.length === visibleGroups().length, moved: false };
  updateHistoryButtons();
  document.querySelectorAll('.pair-optimize').forEach(button => { button.disabled = true; });
  hoverGroup(null);
  updatePointerCursor();
  return true;
}
function moveAtoms(entry, place) {
  const positions = entry.start.map(point => point.toArray());
  for (const index of entry.indices) positions[index] = place(entry.start[index].clone()).toArray();
  applyAtomSnapshot(entry.group, ligandWorldSnapshot(positions));
}
function dragGesture(event) {
  if (!gesture && objectDragCandidate && event.pointerId === objectDragCandidate.pointerId &&
      Math.hypot(event.clientX - objectDragCandidate.x, event.clientY - objectDragCandidate.y) >= 4) {
    beginGesture(objectDragCandidate.kind, objectDragCandidate.x, objectDragCandidate.y,
      objectDragCandidate.group, objectDragCandidate.atomMode);
    objectDragCandidate = null;
  }
  if (!gesture) return;
  const g = gesture, dx = event.clientX - g.x, dy = event.clientY - g.y;
  if (Math.abs(dx) + Math.abs(dy) < 1 && !g.moved) return;
  const firstMove = !g.moved;
  g.moved = true;
  const right = new Vector3(1, 0, 0).applyQuaternion(g.orientation);
  const up = new Vector3(0, 1, 0).applyQuaternion(g.orientation);
  if (g.kind === 'move') {
    const scale = stage.viewerControls.getCanvasScaleFactor();
    const delta = right.multiplyScalar(dx * scale).add(up.multiplyScalar(-dy * scale));
    for (const entry of g.entries) applyTransform(entry.group, {
      position: new Vector3(...entry.before.position).add(delta).toArray(), rotation: entry.before.rotation
    });
    for (const entry of g.atomEntries || []) moveAtoms(entry, point => point.add(delta));
  } else {
    const turn = new Quaternion().setFromAxisAngle(up, dx * 0.008)
      .multiply(new Quaternion().setFromAxisAngle(right, dy * 0.008));
    for (const entry of g.atomEntries || [])
      moveAtoms(entry, point => point.sub(g.pivot).applyQuaternion(turn).add(g.pivot));
    for (const entry of g.entries) {
      const center = entry.worldCenter.clone().sub(g.pivot).applyQuaternion(turn).add(g.pivot);
      const position = center.sub(entry.localCenter);
      const rotation = turn.clone().multiply(new Quaternion(...entry.before.rotation));
      applyTransform(entry.group, { position: position.toArray(), rotation: rotation.toArray() });
    }
  }
  updateOverlayPositions();
  if (!g.preservesInterfaces) {
    scheduleAnalysis(16, true);
    if (firstMove) renderInterfaces(displayedPairs);
  }
  event.preventDefault(); event.stopPropagation();
}
function endGesture(event) {
  objectDragCandidate = null;
  if (!gesture) return;
  const g = gesture;
  gesture = null;
  if (g.atomEntries) {
    if (g.moved) {
      suppressMoveClick = true;
      setTimeout(() => { suppressMoveClick = false; }, 0);
      finishAtomGesture(g);
    }
    updateHistoryButtons();
    updatePointerCursor();
    event.preventDefault(); event.stopPropagation();
    return;
  }
  if (g.moved) {
    suppressMoveClick = true;
    setTimeout(() => { suppressMoveClick = false; }, 0);
    record(g.entries.map(entry => ({ group: entry.group, state: entry.before })),
      g.entries.map(entry => ({ group: entry.group, state: transform(entry.group) })), g.preservesInterfaces);
    if (!g.preservesInterfaces) scheduleAnalysis();
  }
  if (!g.moved || g.preservesInterfaces) renderInterfaces(displayedPairs);
  updateHistoryButtons();
  updatePointerCursor();
  event.preventDefault(); event.stopPropagation();
}
let cursorFrame = 0;
let cursorPoint = null;
const lassoLayer = $('lasso-layer');
function lassoPoint(event) {
  const rect = lassoLayer.getBoundingClientRect();
  return [Math.max(0, Math.min(rect.width, event.clientX - rect.left)),
    Math.max(0, Math.min(rect.height, event.clientY - rect.top))];
}
function lassoHits(polygon) {
  const xs = polygon.map(point => point[0]), ys = polygon.map(point => point[1]);
  const minX = Math.min(...xs), maxX = Math.max(...xs);
  const minY = Math.min(...ys), maxY = Math.max(...ys);
  const height = lassoLayer.clientHeight, position = new Vector3();
  return visibleGroups().filter(group => {
    const atoms = group.fitAtoms, stride = Math.max(1, Math.ceil(atoms.length / 3000));
    for (let i = 0; i < atoms.length; i += stride) {
      const screen = stage.viewerControls.getPositionOnCanvas(world(group, atoms[i], position));
      const x = screen.x, y = height - screen.y;
      if (x >= minX && x <= maxX && y >= minY && y <= maxY && pointInPolygon(x, y, polygon))
        return true;
    }
    return false;
  });
}
// Ligand atoms inside the lasso, per molecule; proteins are only selected whole, when no ligand atom is hit.
function lassoAtomHits(polygon) {
  const xs = polygon.map(point => point[0]), ys = polygon.map(point => point[1]);
  const minX = Math.min(...xs), maxX = Math.max(...xs), minY = Math.min(...ys), maxY = Math.max(...ys);
  const height = lassoLayer.clientHeight, position = new Vector3(), hits = new Map();
  for (const group of visibleGroups()) if (group.type === 'ligand') group.atoms.forEach((atom, index) => {
    if (atom.element === 'H' || atom.element === 'D') return;
    const screen = stage.viewerControls.getPositionOnCanvas(world(group, atom, position));
    const x = screen.x, y = height - screen.y;
    if (x >= minX && x <= maxX && y >= minY && y <= maxY && pointInPolygon(x, y, polygon)) {
      if (!hits.has(group)) hits.set(group, new Set());
      hits.get(group).add(index);
    }
  });
  return hits;
}
lassoLayer.addEventListener('pointerdown', event => {
  if (event.button !== 0 || !selectionMode) return;
  selectionStroke = { pointerId: event.pointerId, points: [lassoPoint(event)], additive: event.shiftKey };
  const rect = lassoLayer.getBoundingClientRect();
  $('lasso-svg').setAttribute('viewBox', `0 0 ${rect.width} ${rect.height}`);
  lassoLayer.setPointerCapture(event.pointerId);
  event.preventDefault();
});
lassoLayer.addEventListener('pointermove', event => {
  if (!selectionStroke || event.pointerId !== selectionStroke.pointerId) return;
  const point = lassoPoint(event), previous = selectionStroke.points.at(-1);
  if (Math.hypot(point[0] - previous[0], point[1] - previous[1]) < 3) return;
  if (selectionMode === 'box') {
    const [x0, y0] = selectionStroke.points[0];
    $('lasso-path').setAttribute('d', `M${x0} ${y0}H${point[0]}V${point[1]}H${x0}Z`);
    event.preventDefault();
    return;
  }
  if (selectionStroke.points.length >= 1024) return;
  selectionStroke.points.push(point);
  $('lasso-path').setAttribute('d', selectionStroke.points.map(([x, y], i) =>
    `${i ? 'L' : 'M'}${x.toFixed(1)} ${y.toFixed(1)}`).join(' ') + ' Z');
  event.preventDefault();
});
lassoLayer.addEventListener('pointerup', event => {
  if (!selectionStroke || event.pointerId !== selectionStroke.pointerId) return;
  const { points, additive } = selectionStroke;
  const point = lassoPoint(event), previous = points.at(-1);
  if (selectionMode === 'box') {
    points.push([point[0], points[0][1]], point, [points[0][0], point[1]]);
  } else if (Math.hypot(point[0] - previous[0], point[1] - previous[1]) >= 3) points.push(point);
  lassoLayer.releasePointerCapture(event.pointerId);
  const xs = points.map(item => item[0]), ys = points.map(item => item[1]);
  if (points.length >= 3 && (Math.max(...xs) - Math.min(...xs)) *
      (Math.max(...ys) - Math.min(...ys)) > 36) {
    const atomHits = lassoAtomHits(points), add = additive || event.shiftKey;
    if (atomHits.size) {
      if (add) for (const [group, indices] of atomSelection)
        atomHits.set(group, new Set([...(atomHits.get(group) || []), ...indices]));
      selectAtoms(atomHits);
    } else {
      const hits = lassoHits(points);
      selectGroups(add ? [...selected, ...hits] : hits);
    }
  } else {
    const rect = lassoLayer.getBoundingClientRect();
    const pick = stage.pickingControls.pick(point[0], rect.height - point[1]);
    const group = groupAtPick(pick), atom = atomAtPick(pick);
    if (atom) toggleAtom(atom, additive || event.shiftKey);
    else if (group && !group.hidden) selectGroup(group, additive || event.shiftKey);
    else if (!additive && !event.shiftKey) selectGroups([]);
  }
  stopSelection();
  event.preventDefault();
});
lassoLayer.addEventListener('pointercancel', event => {
  if (event.pointerId === selectionStroke?.pointerId) stopSelection();
});
let pressAt = null;
canvas.addEventListener('pointerdown', event => { pressAt = [event.clientX, event.clientY]; }, true);
canvas.addEventListener('click', event => {
  if (suppressMoveClick) { suppressMoveClick = false; return; }
  // A drag that rotated or panned the view is not a click on empty canvas.
  if (pressAt && Math.hypot(event.clientX - pressAt[0], event.clientY - pressAt[1]) > 4) return;
  if (event.button !== 0 || editGroup || drawMode || loadCount || optimizationPending || gesture) return;
  const rect = canvas.getBoundingClientRect();
  const pick = stage.pickingControls.pick(event.clientX - rect.left, rect.bottom - event.clientY);
  const atom = atomAtPick(pick), group = groupAtPick(pick);
  if (atom) toggleAtom(atom, event.shiftKey);
  else if (group && !group.hidden) selectGroup(group, event.shiftKey);
  else selectGroups([]);
});
canvas.addEventListener('pointermove', event => {
  if (event.pointerType === 'touch') return;
  cursorPoint = [event.clientX, event.clientY];
  pointerState.buttons = event.buttons;
  pointerState.shift = event.shiftKey;
  pointerState.ctrl = event.ctrlKey;
  if (!cursorFrame) cursorFrame = requestAnimationFrame(() => {
    cursorFrame = 0;
    if (cursorPoint && (editGroup || drawMode) && !drawCandidate && !gesture &&
        !loadCount && !optimizationPending) {
      const rect = canvas.getBoundingClientRect();
      const x = cursorPoint[0] - rect.left, y = rect.bottom - cursorPoint[1];
      showEditPreview(editTarget(stage.pickingControls.pick(x, y), x, y));
    } else updatePointerCursor();
  });
});
canvas.addEventListener('pointerleave', () => {
  cursorPoint = null;
  pointerState.buttons = 0;
  showEditPreview(null);
  updatePointerCursor();
});
window.addEventListener('pointerup', () => {
  pointerState.buttons = 0;
  updatePointerCursor();
});
window.addEventListener('keydown', event => {
  if (event.key === 'Shift') { pointerState.shift = true; updatePointerCursor(); }
  if (event.key === 'Control') { pointerState.ctrl = true; updatePointerCursor(); }
});
window.addEventListener('keyup', event => {
  if (event.key === 'Shift') { pointerState.shift = false; updatePointerCursor(); }
  if (event.key === 'Control') { pointerState.ctrl = false; updatePointerCursor(); }
});
window.addEventListener('blur', () => {
  pointerState.shift = false;
  pointerState.ctrl = false;
  pointerState.buttons = 0;
  updatePointerCursor();
});
canvas.addEventListener('pointerdown', event => {
  drawCandidate = null;
  if ((editGroup || drawMode) && editTool !== 'erase' && event.button === 0 && !event.shiftKey &&
      !event.altKey && !event.ctrlKey && !event.metaKey && !loadCount && !optimizationPending) {
    const rect = canvas.getBoundingClientRect();
    const x = event.clientX - rect.left, y = rect.bottom - event.clientY;
    const pick = stage.pickingControls.pick(x, y);
    const target = editTarget(pick, x, y);
    if (target?.kind === 'atom')
      drawCandidate = { group: target.group, index: target.index, x: event.clientX, y: event.clientY, pointerId: event.pointerId };
    else if ((editTool === 'bond' || editTool === 'peg') && !pick?.component)
      drawCandidate = { group: null, x: event.clientX, y: event.clientY, pointerId: event.pointerId };
    if (editTool === 'peg' && drawCandidate) {
      if (drawCandidate.group) {
        try {
          const graph = heavyGraph(ligandGraph(drawCandidate.group));
          drawCandidate.pegAnchor = graph.index.get(drawCandidate.index);
          drawCandidate.pegInput = { atoms: graph.atoms.map(atom => {
            const point = world(drawCandidate.group, atom);
            return { ...atom, x: point.x, y: point.y, z: point.z };
          }), bonds: graph.bonds };
          drawCandidate.pegGraphs = new Map([[drawCandidate.group,
            { ...drawCandidate.pegInput, index: graph.index }]]);
        } catch { drawCandidate.pegInput = null; }
      } else {
        const origin = pointOnViewPlane(x, y);
        drawCandidate.pegAnchor = 0;
        drawCandidate.pegInput = { atoms: [{ x: origin.x, y: origin.y, z: origin.z,
          element: 'O' }], bonds: [] };
      }
      const atom = drawCandidate.pegInput?.atoms[drawCandidate.pegAnchor];
      if (atom) {
        drawCandidate.pegOrigin = new Vector3(atom.x, atom.y, atom.z);
        drawCandidate.pegPath = [[atom.x, atom.y, atom.z]];
      }
    }
    return;
  }
  objectDragCandidate = null;
  const kind = event.button === 2 || event.button === 0 && (event.shiftKey || event.ctrlKey) ? 'move' :
    event.button === 0 || event.button === 1 ? 'rotate' : null;
  if (!kind || event.altKey || event.metaKey ||
      loadCount || optimizationPending || editGroup || drawMode) return;
  const rect = canvas.getBoundingClientRect();
  const pick = stage.pickingControls.pick(event.clientX - rect.left, rect.bottom - event.clientY);
  const group = groupAtPick(pick);
  const atom = atomAtPick(pick);
  const atomMode = !!atom && !!atomSelection.get(atom.group)?.has(atom.index);
  if (group && !group.hidden)
    objectDragCandidate = { group, x: event.clientX, y: event.clientY, pointerId: event.pointerId, kind, atomMode };
}, true);
function pegEndpointAt(candidate, event) {
  if (!candidate.group || !candidate.pegInput || !candidate.pegGraphs) return null;
  const rect = canvas.getBoundingClientRect();
  const x = event.clientX - rect.left, y = rect.bottom - event.clientY;
  const pick = stage.pickingControls.pick(x, y);
  const pickedGroup = groups.find(group => group.component === pick?.component);
  if (pickedGroup && pickedGroup.type !== 'ligand') return null;
  const picked = editTarget(pick, x, y);
  let nearest = picked?.kind === 'atom' ? picked : null;
  if (!nearest) {
    let best = 15 ** 2;
    const candidates = pickedGroup ? [pickedGroup] : visibleGroups().filter(group => group.type === 'ligand');
    for (const group of candidates) for (let index = 0; index < group.atoms.length; index++) {
      const atom = group.atoms[index];
      if (atom.element === 'H' || atom.element === 'D') continue;
      const point = stage.viewerControls.getPositionOnCanvas(world(group, atom));
      const d2 = (point.x - x) ** 2 + (point.y - y) ** 2;
      if (d2 < best) { best = d2; nearest = { group, kind: 'atom', index }; }
    }
  }
  if (!nearest || nearest.group === candidate.group && nearest.index === candidate.index) return null;
  let graph = candidate.pegGraphs.get(nearest.group);
  if (!graph) {
    try {
      const heavy = heavyGraph(ligandGraph(nearest.group));
      graph = { atoms: heavy.atoms.map(atom => {
        const point = world(nearest.group, atom);
        return { ...atom, x: point.x, y: point.y, z: point.z };
      }), bonds: heavy.bonds, index: heavy.index };
      candidate.pegGraphs.set(nearest.group, graph);
    } catch { return null; }
  }
  const target = graph.index.get(nearest.index);
  if (target === undefined) return null;
  const source = candidate.pegInput.atoms[candidate.pegAnchor];
  const first = ['O', 'N', 'S'].includes(source.element) ? 'C' : 'O';
  const last = ['O', 'N', 'S'].includes(graph.atoms[target].element) ? 'C' : 'O';
  if (!canGrow(candidate.pegInput.atoms, candidate.pegInput.bonds,
    candidate.pegAnchor, 1, first) ||
      !canGrow(graph.atoms, graph.bonds, target, 1, last)) return null;
  return { ...nearest, heavyIndex: target };
}
function drawEndpointAt(candidate, event) {
  if (!candidate.group) return null;
  const rect = canvas.getBoundingClientRect();
  const x = event.clientX - rect.left, y = rect.bottom - event.clientY;
  const target = editTarget(stage.pickingControls.pick(x, y), x, y);
  if (target?.kind !== 'atom' || target.group === candidate.group && target.index === candidate.index)
    return null;
  try {
    candidate.endpointGraphs ||= new Map();
    const graphFor = group => {
      if (!candidate.endpointGraphs.has(group))
        candidate.endpointGraphs.set(group, heavyGraph(ligandGraph(group)));
      return candidate.endpointGraphs.get(group);
    };
    const source = graphFor(candidate.group), destination = graphFor(target.group);
    const a = source.index.get(candidate.index), b = destination.index.get(target.index);
    if (a === undefined || b === undefined) return null;
    const valid = candidate.group === target.group ?
      canCloseRing(source.atoms, source.bonds, a, b, 1) &&
        world(candidate.group, source.atoms[a]).distanceTo(world(target.group, destination.atoms[b])) <= 6 :
      canGrow(source.atoms, source.bonds, a, 1, destination.atoms[b].element) &&
        canGrow(destination.atoms, destination.bonds, b, 1, source.atoms[a].element);
    return { ...target, valid };
  } catch { return null; }
}
function pegDrag(candidate, event) {
  if (!candidate.pegOrigin) return null;
  const rect = canvas.getBoundingClientRect();
  const end = pointOnViewPlane(event.clientX - rect.left, rect.bottom - event.clientY,
    candidate.pegOrigin);
  const point = end.toArray();
  const path = candidate.pegPath;
  const last = path.at(-1);
  const step = Math.hypot(...point.map((value, i) => value - last[i]));
  if (step > 0.25) path.push(point);
  else if (path.length > 1) path[path.length - 1] = point;
  else path.push(point);
  const snapped = candidate.pegTarget && candidate.pegGraphs?.get(candidate.pegTarget.group)
    ?.atoms[candidate.pegTarget.heavyIndex];
  const sampled = path.map(point => [...point]);
  if (snapped) sampled[sampled.length - 1] = [snapped.x, snapped.y, snapped.z];
  const delta = (snapped ? new Vector3(snapped.x, snapped.y, snapped.z) : end)
    .sub(candidate.pegOrigin);
  let length = 0;
  for (let i = 1; i < sampled.length; i++)
    length += Math.hypot(...sampled[i].map((value, j) => value - sampled[i - 1][j]));
  const dx = event.clientX - candidate.x, dy = event.clientY - candidate.y;
  const side = pointOnViewPlane(candidate.x - rect.left - dy,
    rect.bottom - candidate.y - dx, candidate.pegOrigin)
    .sub(candidate.pegOrigin).normalize();
  return { direction: delta.length() ? delta.normalize().toArray() : [1, 0, 0],
    side: side.toArray(),
    path: sampled,
    repeats: pegUnitsForDistance(length,
      candidate.pegInput.atoms[candidate.pegAnchor].element) };
}
function clearPegPreview() {
  if (!pegPreviewAtoms.count && !pegPreviewBonds.count) return;
  pegPreviewAtoms.count = pegPreviewBonds.count = 0;
  stage.viewer.requestRender();
}
const pegOxygenColor = new Color('#d72222'), pegCarbonColor = new Color('#65717a');
function growPegPreview(neededAtoms, neededBonds) {
  if (neededAtoms <= pegPreviewAtoms.instanceMatrix.count &&
      neededBonds <= pegPreviewBonds.instanceMatrix.count) return;
  const capacity = 2 ** Math.ceil(Math.log2(Math.max(32, neededAtoms, neededBonds)));
  stage.viewer.translationGroup.remove(pegPreviewAtoms, pegPreviewBonds);
  pegPreviewAtoms = new InstancedMesh(pegPreviewAtoms.geometry, pegPreviewAtoms.material, capacity);
  pegPreviewBonds = new InstancedMesh(pegPreviewBonds.geometry, pegPreviewBonds.material, capacity);
  pegPreviewAtoms.count = pegPreviewBonds.count = 0;
  pegPreviewAtoms.frustumCulled = pegPreviewBonds.frustumCulled = false;
  stage.viewer.translationGroup.add(pegPreviewBonds, pegPreviewAtoms);
}
function updatePegPreview(candidate, drag) {
  let input = candidate.pegInput, target = null, path = drag?.path;
  const endpoint = candidate.pegTarget;
  if (input && endpoint) {
    const other = candidate.pegGraphs.get(endpoint.group);
    if (endpoint.group === candidate.group) target = endpoint.heavyIndex;
    else {
      candidate.pegMerged ||= new Map();
      if (!candidate.pegMerged.has(endpoint.group)) {
        const offset = input.atoms.length;
        candidate.pegMerged.set(endpoint.group, {
          atoms: [...input.atoms, ...other.atoms],
          bonds: [...input.bonds, ...other.bonds.map(([a, b, order]) =>
            [a + offset, b + offset, order])]
        });
      }
      input = candidate.pegMerged.get(endpoint.group);
      target = candidate.pegInput.atoms.length + endpoint.heavyIndex;
    }
    const atom = input.atoms[target];
    path = [...drag.path.slice(0, -1), [atom.x, atom.y, atom.z]];
  }
  const result = input && drag && pegFragment(input.atoms, input.bonds,
    candidate.pegAnchor, drag.direction, drag.repeats, drag.side, path, target);
  if (!result) { clearPegPreview(); return; }
  const firstAtom = candidate.group ? input.atoms.length : 0;
  const firstBond = candidate.group ? input.bonds.length : 0;
  growPegPreview(result.atoms.length - firstAtom, result.bonds.length - firstBond);
  const matrix = new Matrix4(), start = new Vector3(), end = new Vector3();
  const direction = new Vector3(), midpoint = new Vector3(), quaternion = new Quaternion();
  const up = new Vector3(0, 1, 0), scale = new Vector3();
  for (let i = firstAtom; i < result.atoms.length; i++) {
    const atom = result.atoms[i], index = i - firstAtom;
    matrix.makeTranslation(atom.x, atom.y, atom.z);
    pegPreviewAtoms.setMatrixAt(index, matrix);
    pegPreviewAtoms.setColorAt(index, atom.element === 'O' ? pegOxygenColor : pegCarbonColor);
  }
  for (let i = firstBond; i < result.bonds.length; i++) {
    const [a, b] = result.bonds[i];
    start.set(result.atoms[a].x, result.atoms[a].y, result.atoms[a].z);
    end.set(result.atoms[b].x, result.atoms[b].y, result.atoms[b].z);
    direction.subVectors(end, start);
    const length = direction.length();
    quaternion.setFromUnitVectors(up, direction.multiplyScalar(1 / length));
    midpoint.addVectors(start, end).multiplyScalar(0.5);
    matrix.compose(midpoint, quaternion, scale.set(1, length, 1));
    pegPreviewBonds.setMatrixAt(i - firstBond, matrix);
  }
  pegPreviewAtoms.count = result.atoms.length - firstAtom;
  pegPreviewBonds.count = result.bonds.length - firstBond;
  pegPreviewAtoms.instanceMatrix.needsUpdate = true;
  pegPreviewAtoms.instanceColor.needsUpdate = true;
  pegPreviewBonds.instanceMatrix.needsUpdate = true;
  stage.viewer.requestRender();
}
window.addEventListener('pointermove', event => {
  const candidate = drawCandidate;
  if (!candidate || event.pointerId !== candidate.pointerId) return;
  const dx = event.clientX - candidate.x, dy = event.clientY - candidate.y;
  const preview = $('draw-preview');
  if (Math.hypot(dx, dy) < 6) { preview.hidden = true; clearPegPreview(); return; }
  const rect = $('viewport').getBoundingClientRect();
  if (editTool === 'peg') {
    candidate.endpoint = null;
    candidate.pegTarget = pegEndpointAt(candidate, event);
    showEditPreview(candidate.pegTarget ? { ...candidate.pegTarget, connect: true } : null);
    const drag = pegDrag(candidate, event);
    if (!drag) { preview.hidden = true; clearPegPreview(); return; }
    preview.dataset.peg = `PEG${drag.repeats}`;
    preview.style.left = `${event.clientX - rect.left + 12}px`;
    preview.style.top = `${event.clientY - rect.top + 12}px`;
    updatePegPreview(candidate, drag);
  } else {
    candidate.endpoint = drawEndpointAt(candidate, event);
    showEditPreview(candidate.endpoint ? { ...candidate.endpoint,
      connect: candidate.endpoint.valid, blocked: !candidate.endpoint.valid } : null);
    const endpoint = candidate.endpoint?.valid ? candidate.endpoint : null;
    const point = endpoint && stage.viewerControls.getPositionOnCanvas(
      world(endpoint.group, endpoint.group.atoms[endpoint.index]));
    const endX = point ? rect.left + point.x : event.clientX;
    const endY = point ? rect.bottom - point.y : event.clientY;
    preview.dataset.peg = '';
    preview.dataset.connection = candidate.endpoint ? candidate.endpoint.valid ? 'valid' : 'blocked' : '';
    preview.style.left = `${candidate.x - rect.left}px`;
    preview.style.top = `${candidate.y - rect.top}px`;
    preview.style.width = `${Math.hypot(endX - candidate.x, endY - candidate.y)}px`;
    preview.style.transform = `rotate(${Math.atan2(endY - candidate.y, endX - candidate.x)}rad)`;
  }
  preview.hidden = false;
}, true);
window.addEventListener('pointerup', event => {
  const candidate = drawCandidate;
  const endpoint = candidate && editTool === 'peg' ? pegEndpointAt(candidate, event) :
    candidate ? drawEndpointAt(candidate, event) : null;
  drawCandidate = null;
  $('draw-preview').hidden = true;
  clearPegPreview();
  showEditPreview(null);
  if (!candidate || event.pointerId !== candidate.pointerId) return;
  const dx = event.clientX - candidate.x, dy = event.clientY - candidate.y;
  if (Math.hypot(dx, dy) < 6) return;
  suppressEditClick = true;
  setTimeout(() => { suppressEditClick = false; }, 0);
  if (!candidate.group) {
    const rect = canvas.getBoundingClientRect();
    const orientation = viewOrientation();
    const direction = new Vector3(dx, -dy, 0).applyQuaternion(orientation).normalize();
    const peg = editTool === 'peg' ? pegDrag(candidate, event) : null;
    placeStandalone(candidate.x - rect.left, rect.bottom - candidate.y,
      peg?.direction || direction.toArray(), peg?.repeats || 1, peg?.side || null,
      peg?.path || null);
    return;
  }
  if (endpoint && editTool === 'peg') {
    candidate.pegTarget = endpoint;
    const peg = pegDrag(candidate, event);
    if (peg) bridgePeg(candidate, endpoint.group, endpoint.index, peg);
    return;
  }
  const rect = canvas.getBoundingClientRect();
  const pick = stage.pickingControls.pick(event.clientX - rect.left, rect.bottom - event.clientY);
  const targetGroup = groupAtPick(pick);
  const target = pick?.atom || pick?.closestBondAtom;
  editGroup = candidate.group;
  drawMode = false;
  renderGroups();
  if (editTool === 'peg' && targetGroup?.type === 'ligand' &&
      Number.isInteger(target?.index) &&
      (targetGroup !== candidate.group || target.index !== candidate.index)) {
    status('Cannot connect PEG to this atom.');
    return;
  }
  if (editTool !== 'peg' && endpoint?.group === candidate.group) {
    connectLigandAtoms(candidate.group, candidate.index, endpoint.index);
    return;
  }
  if (editTool !== 'peg' && endpoint) {
    connectLigandGroups(candidate.group, candidate.index, endpoint.group, endpoint.index);
    return;
  }
  if (targetGroup && targetGroup !== candidate.group) return;
  const orientation = viewOrientation();
  const direction = new Vector3(1, 0, 0).applyQuaternion(orientation).multiplyScalar(dx)
    .add(new Vector3(0, 1, 0).applyQuaternion(orientation).multiplyScalar(-dy)).normalize();
  if (ringTemplates[editTool] || editTool === 'peg') {
    const peg = editTool === 'peg' ? pegDrag(candidate, event) : null;
    addFragment(candidate.group, candidate.index, peg?.direction || direction.toArray(), null,
      editTool, peg?.repeats || 1, peg?.side || null, peg?.path || null);
  }
  else if (editTool === 'bond')
    growLigandAtom(candidate.group, candidate.index, direction.toArray(), 'C');
  else if (atomTools.includes(editTool))
    growLigandAtom(candidate.group, candidate.index, direction.toArray());
}, true);
window.addEventListener('pointercancel', () => {
  drawCandidate = null;
  $('draw-preview').hidden = true;
  clearPegPreview();
  showEditPreview(null);
}, true);
window.addEventListener('pointermove', dragGesture, true);
window.addEventListener('pointerup', endGesture, true);
window.addEventListener('pointercancel', endGesture, true);

let searchRevision = 0;
function clearSearchResults() {
  searchRevision++;
  $('search-results').replaceChildren();
  $('search-results').hidden = true;
}
async function fetchPdb(id) {
  let response = await fetch(`https://files.rcsb.org/download/${id}.pdb`);
  let format = 'pdb';
  if (!response.ok) {
    response = await fetch(`https://files.rcsb.org/download/${id}.cif`);
    format = 'cif';
  }
  if (!response.ok) throw new Error(`PDB ${id} is unavailable.`);
  await addStructure(await response.text(), id, format, true, true);
}
async function searchPdb(query, revision) {
  const body = {
    query: { type: 'group', logical_operator: 'and', nodes: [
      { type: 'terminal', service: 'full_text', parameters: { value: query } },
      { type: 'terminal', service: 'text', parameters: {
        attribute: 'rcsb_entry_info.polymer_entity_count_protein', operator: 'greater_or_equal', value: 1
      } }
    ] },
    return_type: 'entry', request_options: { paginate: { start: 0, rows: 5 } }
  };
  const response = await fetch('https://search.rcsb.org/rcsbsearch/v2/query', {
    method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body)
  });
  if (response.status === 204) throw new Error(`No PDB matches for “${query}”.`);
  if (!response.ok) throw new Error('PDB search is unavailable.');
  const ids = (await response.json()).result_set.map(item => item.identifier);
  if (revision !== searchRevision) return;
  const results = $('search-results');
  for (let i = 0; i < ids.length; i++) {
    const button = document.createElement('button');
    const code = document.createElement('strong');
    const title = document.createElement('span');
    code.textContent = ids[i];
    button.append(code, title);
    button.addEventListener('click', () => {
      clearSearchResults();
      queueLoad(() => fetchPdb(ids[i]));
    });
    results.append(button);
    fetch(`https://data.rcsb.org/rest/v1/core/entry/${ids[i]}`)
      .then(entry => entry.ok ? entry.json() : null)
      .then(entry => { if (revision === searchRevision) title.textContent = entry?.struct?.title || ''; })
      .catch(() => {});
  }
  results.hidden = false;
}
const moleculeNames = moleculeNamesText.split('\n').filter(name => name && !name.startsWith('#'));
const moleculeNameSet = new Set(moleculeNames);
function moleculeSuggestions() {
  const query = $('fetch-input').value.trim().toLowerCase();
  const results = $('search-results');
  if (query.length < 2 || /[\d\[\]()@=#\\/]/.test(query)) { results.hidden = true; return; }
  const matches = moleculeNames.filter(name => name.startsWith(query)).slice(0, 6);
  if (matches.length < 6) for (const name of moleculeNames) {
    if (matches.length === 6) break;
    if (name.includes(query) && !matches.includes(name)) matches.push(name);
  }
  for (const name of matches) {
    const button = document.createElement('button');
    button.textContent = name;
    button.addEventListener('click', () => {
      $('fetch-input').value = name;
      clearSearchResults();
      queueLoad(() => fetchMolecule(name));
    });
    results.append(button);
  }
  results.hidden = !matches.length;
}
function looksLikeSmiles(query) {
  if (/^\d+$/.test(query)) return false;
  if (/^smiles:/i.test(query)) return true;
  if (/[\[\]()@=#\\/%+]/.test(query)) return true;
  return /^(?:Br|Cl|Si|Se|Na|Li|Mg|Ca|Zn|Fe|B|C|N|O|P|S|F|I|H|b|c|n|o|p|s|\d)+$/.test(query);
}
async function fetchMolecule(query) {
  const smiles = query.replace(/^smiles:\s*/i, '');
  const base = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/';
  const response = looksLikeSmiles(query) ? await fetch(base + 'smiles/SDF?record_type=3d', {
    method: 'POST', body: new URLSearchParams({ smiles })
  }) : await fetch(base + (/^\d+$/.test(query) ? `cid/${query}` : `name/${encodeURIComponent(query)}`) + '/SDF?record_type=3d');
  if (!response.ok) throw new Error(`No 3D molecule found for “${query}”.`);
  await addStructure(await response.text(), query, 'sdf', true, true);
}
$('fetch-input').addEventListener('input', () => {
  clearSearchResults();
  moleculeSuggestions();
});
$('fetch-input').addEventListener('keydown', event => {
  if (event.key === 'Enter') { event.preventDefault(); loadQuery(); }
  if (event.key === 'Escape') clearSearchResults();
});
function loadQuery() {
  if (isLocked()) return;
  const query = $('fetch-input').value.trim();
  if (!query) { status('Enter a protein or molecule name, ID, or SMILES.'); return; }
  clearSearchResults();
  const revision = searchRevision;
  queueLoad(async () => {
    const id = query.toUpperCase();
    if (/^[A-Z0-9]{4}$/.test(id)) {
      try { await fetchPdb(id); return; }
      catch (error) { if (error.message !== `PDB ${id} is unavailable.`) throw error; }
    }
    if (/^\d+$/.test(query) || looksLikeSmiles(query) || moleculeNameSet.has(query.toLowerCase())) {
      await fetchMolecule(query);
      return;
    }
    try { await fetchMolecule(query); }
    catch (error) {
      if (error.message !== `No 3D molecule found for “${query}”.`) throw error;
      await searchPdb(query, revision);
    }
  });
}
$('upload').addEventListener('click', () => $('upload-input').click());
$('export-pdb').addEventListener('click', exportPdb);
$('upload-input').addEventListener('change', event => {
  const file = event.target.files?.[0];
  event.target.value = '';
  if (!file) return;
  const extension = file.name.split('.').pop().toLowerCase();
  const format = extension === 'mmcif' ? 'cif' : extension;
  if (!['pdb', 'cif', 'sdf'].includes(format)) { status('Choose a PDB, CIF, or SDF file.'); return; }
  clearSearchResults();
  queueLoad(async () => addStructure(await file.text(), file.name, format, true, true));
});
$('fit').addEventListener('click', () => { if (!isLocked()) fitView(); });
$('undo').addEventListener('click', undo);
$('redo').addEventListener('click', redo);
$('move-mode').addEventListener('click', () => stopEditing());
$('lasso-mode').addEventListener('click', () => startSelection('lasso'));
$('box-mode').addEventListener('click', () => startSelection('box'));
document.querySelectorAll('.edit-toolbar button, #erase-mode').forEach(button => button.addEventListener('click', () => {
  const tool = button.dataset.tool || button.dataset.element || button.dataset.fragment || 'erase';
  if (!editGroup && !drawMode) startDrawing(tool);
  else editTool = tool;
  showEditPreview(null);
  renderGroups();
}));
function followerLigands(protein) {
  return groups.filter(group => group.type === 'ligand' && (() => {
    let owner = null, mostContacts = 0;
    for (const pair of displayedPairs) {
      if (pair.clashes || pair.contacts < 3) continue;
      const partnerId = pair.a === group.id ? pair.b : pair.b === group.id ? pair.a : null;
      const partner = groups.find(item => item.id === partnerId);
      if (partner?.type === 'protein' && pair.contacts > mostContacts) {
        owner = partner;
        mostContacts = pair.contacts;
      }
    }
    return owner === protein;
  })()).map(group => group.id);
}
let scoresWereCurrent = true;
// Shows the optimization's progress as a fill behind the active Optimize button.
function setOptimizeProgress(fraction) {
  optimizeProgress = fraction;
  document.querySelector('.pair-optimize.busy')?.style.setProperty('--progress', `${Math.round(100 * fraction)}%`);
}
function beginOptimization(key) {
  optimizeProgress = 0;
  stopSelection();
  optimizationPending = true;
  optimizingKey = key;
  status('');
  updateHistoryButtons();
  if (analysisTimer) clearTimeout(analysisTimer);
  analysisTimer = null;
  scorePending.fast = scorePending.full = null;
  scoresWereCurrent = renderedRevision === analysisRevision;
  const revision = ++analysisRevision;
  renderInterfaces(displayedPairs);
  return revision;
}
function startPairOptimization(pair, a, b) {
  if (optimizationPending || loadCount || gesture || renderedRevision !== analysisRevision ||
      !groups.includes(a) || !groups.includes(b) || a.type !== 'protein' || b.type !== 'protein') return;
  const revision = beginOptimization(`${pair.a}|${pair.b}`);
  analysis.postMessage({ type: 'optimizePpi', revision, a: a.id, b: b.id, followers: followerLigands(b),
    transforms: visibleGroups().map(group => ({ id: group.id, matrix: group.component.matrix.toArray(),
      rotation: group.component.quaternion.toArray() })) });
}
function startLigandOptimization(group) {
  if (optimizationPending || loadCount || gesture ||
      !groups.includes(group) || group.hidden || group.type !== 'ligand') return;
  const revision = beginOptimization(`ligand:${group.id}`);
  ligandOptimization = { revision, targets: [{ group, targetId: null }], changes: [], unavailable: 0 };
  nextLigandOptimization();
}
window.addEventListener('keydown', event => {
  if (event.altKey || event.target instanceof Element && event.target.closest('input, textarea, select, [contenteditable]')) return;
  // Delete (Windows, and Fn+Delete on Mac) and Backspace (the Mac "delete" key) both remove the selection.
  if ((event.key === 'Delete' || event.key === 'Backspace') && (selected.size || atomSelection.size)) {
    event.preventDefault();
    if (atomSelection.size) void deleteSelectedAtoms(); else deleteSelectedGroups();
    return;
  }
  if (event.key === 'Escape' && atomSelection.size && !selectionMode) { event.preventDefault(); selectAtoms(new Map()); return; }
  if (event.key === 'Escape' && selectionMode) { event.preventDefault(); stopSelection(); return; }
  if (event.key === 'Escape' && (editGroup || drawMode)) { event.preventDefault(); stopEditing(); return; }
  const key = event.key.toLowerCase();
  const modifier = event.ctrlKey || event.metaKey;
  const viewerFocused = $('viewport').contains(document.activeElement);
  if (modifier && key === 'z') {
    event.preventDefault();
    if (event.shiftKey) redo(); else undo();
  } else if (modifier && key === 'y' && !event.shiftKey) {
    event.preventDefault();
    redo();
  } else if (viewerFocused && key === 'home' && !event.shiftKey) {
    event.preventDefault();
    if (!isLocked()) fitView();
  } else if (!modifier && !event.shiftKey && !event.repeat && !isLocked() && toolShortcuts[key]) {
    const button = document.querySelector(toolShortcuts[key]);
    if (button && !button.disabled) {
      event.preventDefault();
      button.click();
    }
  }
});
