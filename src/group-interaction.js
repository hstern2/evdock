export function isGroupHovered(group, hoveredGroup, hoveredPair) {
  return hoveredGroup ? group === hoveredGroup : !!hoveredPair?.groups.includes(group);
}

export function nextSelection(selected, group, toggle) {
  if (!group) return [];
  if (!toggle) return [group];
  return selected.has(group) ? [...selected].filter(item => item !== group) : [...selected, group];
}
