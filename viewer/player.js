/* The browser only renders snapshots; quantum evolution runs in C++. */
(() => {
  'use strict';
  const lessons = window.QSIM_LESSONS;
  const el = id => document.getElementById(id);
  if (!Array.isArray(lessons) || !lessons.length) {
    el('title').textContent = 'Lesson snapshots are missing. Run make visualizations.';
    for (const id of ['reset', 'previous', 'next', 'branch']) el(id).disabled = true;
    return;
  }
  let lessonIndex = 0;
  let stepIndex = 0;
  const epsilon = 1e-10;
  const bitstring = (value, qubits) => value.toString(2).padStart(qubits, '0');
  const number = n => (Math.abs(n) < epsilon ? 0 : n).toFixed(3);
  const project = ([x, y, z]) => [110 + 70*x - 30*y, 95 + 22*y - 70*z];

  function circuit(lesson) {
    el('circuit').innerHTML = '';
    for (let q = lesson.qubits - 1; q >= 0; q--) {
      const row = document.createElement('div');
      row.className = 'wire-row';
      const name = document.createElement('span');
      name.className = 'wire-name'; name.textContent = `q${q}:`;
      row.append(name);
      lesson.steps.forEach((step, index) => {
        const cell = document.createElement('button');
        cell.type = 'button';
        cell.className = `gate${index + 1 === stepIndex ? ' active' : ''}${index + 1 > stepIndex ? ' future' : ''}`;
        cell.setAttribute('aria-label', `Inspect state after step ${index + 1}: ${step.command}, qubit ${q}`);
        if (index + 1 === stepIndex) cell.setAttribute('aria-current', 'step');
        if (step.qubits.includes(q)) {
          const label = document.createElement('span');
          const command = step.command.split(' ')[0];
          const control = command === 'CX' && q === step.qubits[0];
          label.textContent = control ? '' : command === 'CX' ? 'X' : command === 'MEASURE' ? `M → c${q}` : command;
          if (control) label.className = 'control';
          if (command === 'CX' && q === Math.min(...step.qubits)) {
            const connector = document.createElement('i'); connector.className = 'connector'; cell.append(connector);
          }
          cell.append(label);
        }
        cell.addEventListener('click', () => { stepIndex = index + 1; render(); });
        row.append(cell);
      });
      el('circuit').append(row);
    }
  }

  function render() {
    const lesson = lessons[lessonIndex];
    const state = lesson.branches[Number(el('branch').value)][stepIndex];
    const current = lesson.steps[stepIndex - 1];
    const next = lesson.steps[stepIndex];
    el('course').textContent = lesson.course;
    el('title').textContent = lesson.title;
    el('introduction').textContent = lesson.introduction;
    el('position').textContent = stepIndex ? `Step ${stepIndex} / ${lesson.steps.length} · ${current.command}` : `Initial state · ${'0'.repeat(lesson.qubits)}`;
    el('previous').disabled = stepIndex === 0;
    el('reset').disabled = stepIndex === 0;
    el('next').disabled = stepIndex === lesson.steps.length;
    el('prediction').textContent = next ? `${next.command}: ${next.prompt}` : 'Experiment complete. Reset and explain each transition before stepping again.';
    el('observation').textContent = current ? current.observation : 'All qubits start in |0>. Classical bits are initialized to 0; no measurements have been made.';
    el('classical').textContent = `Classical register (cN ... c0): ${state.classical.slice().reverse().join('')}. ${lesson.steps.slice(0, stepIndex).some(s => s.command.startsWith('MEASURE')) ? 'Shows the selected branch; deterministic outcomes remain unchanged by the branch selector.' : 'Initialized, not yet measured.'}`;
    el('commands').textContent = [`INIT ${lesson.qubits} ${lesson.qubits}`, ...lesson.steps.map(s => s.command)].join('\n');
    document.querySelectorAll('#lessons button').forEach((button, i) => button.setAttribute('aria-pressed', String(i === lessonIndex)));
    circuit(lesson);
    el('probabilities').innerHTML = '';
    el('phases').innerHTML = '';
    const reference = state.amplitudes.find(([re, im]) => re*re + im*im > epsilon*epsilon);
    const referenceAngle = reference ? Math.atan2(reference[1], reference[0]) : 0;
    state.amplitudes.forEach(([re, im], basis) => {
      const probability = re*re + im*im;
      const magnitude = Math.sqrt(probability);
      const label = `|${bitstring(basis, lesson.qubits)}⟩`;
      const row = document.createElement('div'); row.className = 'prob-row';
      row.innerHTML = `<span>${label}</span><div class="track"><div class="fill" style="width:${Math.min(100,probability*100)}%"></div></div><span>${(100*probability).toFixed(1)}%</span>`;
      el('probabilities').append(row);
      const phase = document.createElement('div'); phase.className = 'phase';
      const difference = Math.atan2(im,re) - referenceAngle;
      const angle = Math.atan2(Math.sin(difference), Math.cos(difference));
      const ax = 45 + 34*magnitude*Math.cos(angle);
      const ay = 45 - 34*magnitude*Math.sin(angle);
      const arrow = magnitude > epsilon ? `<line x1="45" y1="45" x2="${ax}" y2="${ay}"/><circle cx="${ax}" cy="${ay}" r="2"/>` : '';
      phase.innerHTML = `<svg viewBox="0 0 90 90" role="img" aria-label="${label}, magnitude ${number(magnitude)}, ${magnitude > epsilon ? `phase ${number(angle)} radians` : 'no phase'}"><circle cx="45" cy="45" r="34"/><path d="M11 45H79 M45 11V79" fill="none" stroke="var(--line)"/>${arrow}<text x="73" y="59">0</text><text x="1" y="42">π</text></svg><div>${label}</div><div>${number(re)} ${im < -epsilon ? '−' : '+'} ${number(Math.abs(im))}i</div><div>${magnitude > epsilon ? `${(angle*180/Math.PI).toFixed(0)}°` : 'phase undefined'}</div>`;
      el('phases').append(phase);
    });
    el('bloch').innerHTML = '';
    state.bloch.forEach((vector, q) => {
      const [px, py] = project(vector);
      const r2 = vector.reduce((sum, v) => sum + v*v, 0);
      const r = Math.sqrt(r2);
      const purity = (1 + r2)/2;
      const sphere = document.createElement('div'); sphere.className = 'sphere';
      const description = r < epsilon ? 'Center: locally maximally mixed. For this pure joint state, that indicates entanglement.' : r > 1 - epsilon ? 'Surface: this qubit has a pure state.' : 'Inside sphere: this qubit is entangled with the rest of this pure joint state.';
      sphere.innerHTML = `<svg viewBox="0 0 220 190" role="img" aria-label="Qubit ${q}: Bloch vector ${vector.map(number).join(', ')}. ${description}"><circle cx="110" cy="95" r="70"/><ellipse cx="110" cy="95" rx="70" ry="22"/><ellipse cx="110" cy="95" rx="30" ry="70"/><line x1="40" y1="95" x2="187" y2="95"/><line x1="110" y1="165" x2="110" y2="18"/><line x1="140" y1="73" x2="72" y2="123"/><text x="116" y="16">+Z |0⟩</text><text x="116" y="182">−Z |1⟩</text><text x="188" y="99">+X</text><text x="48" y="136">+Y</text><line class="vector" x1="110" y1="95" x2="${px}" y2="${py}"/><circle class="tip" cx="${px}" cy="${py}" r="4"/></svg><p>q${q}: (${vector.map(number).join(', ')})<br>Length ${number(r)} · purity ${number(purity)}</p><p>${description}</p>`;
      el('bloch').append(sphere);
    });
  }
  lessons.forEach((lesson, index) => {
    const button = document.createElement('button'); button.type = 'button';
    button.textContent = `${String(index+1).padStart(2,'0')} / ${lesson.id}`;
    button.addEventListener('click', () => { lessonIndex = index; stepIndex = 0; render(); });
    el('lessons').append(button);
  });
  el('reset').addEventListener('click', () => { stepIndex = 0; render(); });
  el('previous').addEventListener('click', () => { stepIndex = Math.max(0, stepIndex-1); render(); });
  el('next').addEventListener('click', () => { stepIndex = Math.min(lessons[lessonIndex].steps.length,stepIndex+1); render(); });
  el('branch').addEventListener('change', render);
  render();
})();
