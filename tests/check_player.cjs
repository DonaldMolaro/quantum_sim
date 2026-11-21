// Exercise rendering and navigation with a minimal DOM adapter. This does not
// replace visual browser QA: it checks the player against real lesson snapshots.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const root = path.resolve(__dirname, '..');
class Element {
  constructor() { this.children = []; this.attributes = {}; this.events = {}; this.value = '0'; this.disabled = false; }
  set innerHTML(value) { this.html = value; this.children = []; }
  get innerHTML() { return this.html || ''; }
  append(child) { this.children.push(child); }
  setAttribute(key, value) { this.attributes[key] = value; }
  addEventListener(event, callback) { this.events[event] = callback; }
  click() { if (!this.disabled) this.events.click(); }
}
const html = fs.readFileSync(path.join(root, 'viewer/index.html'), 'utf8');
const elements = Object.fromEntries([...html.matchAll(/id="([^"]+)"/g)].map(match => [match[1], new Element()]));
const document = {
  getElementById(id) { assert.ok(elements[id], `Unknown element: ${id}`); return elements[id]; },
  createElement() { return new Element(); },
  querySelectorAll(selector) { assert.equal(selector, '#lessons button'); return elements.lessons.children; }
};
const context = vm.createContext({ window: {}, document });
vm.runInContext(fs.readFileSync(path.join(root, 'viewer/lessons.js'), 'utf8'), context);
vm.runInContext(fs.readFileSync(path.join(root, 'viewer/player.js'), 'utf8'), context);
assert.equal(elements.lessons.children.length, 3);
assert.equal(elements.previous.disabled, true);
assert.equal(elements.probabilities.children.length, 2);
elements.next.click();
assert.match(elements.probabilities.children[0].innerHTML, /50.0%/);
elements.next.click();
assert.equal(elements.next.disabled, true);
assert.match(elements.classical.textContent, /: 0\./);
elements.branch.value = '1'; elements.branch.events.change();
assert.match(elements.classical.textContent, /: 1\./);
elements.previous.click();
assert.match(elements.probabilities.children[0].innerHTML, /50.0%/);
elements.reset.click();
assert.equal(elements.previous.disabled, true);

elements.lessons.children[1].click();
elements.next.click(); elements.next.click();
assert.match(elements.phases.children[1].innerHTML, /180°/);
elements.next.click();
assert.match(elements.probabilities.children[1].innerHTML, /100.0%/);

elements.lessons.children[2].click();
elements.next.click(); elements.next.click();
assert.equal(elements.probabilities.children.length, 4);
assert.match(elements.probabilities.children[0].innerHTML, /50.0%/);
assert.match(elements.probabilities.children[3].innerHTML, /50.0%/);
assert.match(elements.bloch.children[0].innerHTML, /Length 0.000 · purity 0.500/);
assert.match(elements.bloch.children[1].innerHTML, /Center: locally maximally mixed/);
elements.next.click(); elements.next.click();
assert.match(elements.classical.textContent, /: 11\./);
elements.branch.value = '0'; elements.branch.events.change();
assert.match(elements.classical.textContent, /: 00\./);
// Gate selection must update the same synchronized views as the step buttons.
elements.circuit.children[0].children[2].click();
assert.match(elements.position.textContent, /Step 2 \/ 4/);
assert.match(elements.bloch.children[0].innerHTML, /purity 0.500/);

const missing = vm.createContext({ window: {}, document });
vm.runInContext(fs.readFileSync(path.join(root, 'viewer/player.js'), 'utf8'), missing);
assert.match(elements.title.textContent, /snapshots are missing/);
assert.equal(elements.next.disabled, true);
console.log('Circuit player: navigation, branch selection, phase, Bell views, gate selection, and missing-data handling passed.');
