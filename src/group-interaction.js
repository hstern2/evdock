export function isGroupHovered(group, hoveredGroup, hoveredPair) {
  return hoveredGroup ? group === hoveredGroup : !!hoveredPair?.groups.includes(group);
}

export function nextSelection(selected, group, toggle) {
  if (!group) return [];
  if (!toggle) return [group];
  return selected.has(group) ? [...selected].filter(item => item !== group) : [...selected, group];
}

export function nextMoleculeName(groups) {
  let highest = 0;
  for (const group of groups) if (group.type === 'ligand') {
    const match = /^molecule (\d+)$/i.exec(group.name);
    highest = Math.max(highest, group.drawnNumber || 0, match ? Number(match[1]) : 0);
  }
  return `molecule ${highest + 1}`;
}
