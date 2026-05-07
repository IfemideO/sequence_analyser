// static/app.js
// Frontend logic for the Flask web app

// ── Tab switching ──────────────────────────────────────────
function switchTab(tab) {
  const names = ['type', 'upload', 'drag'];
  document.querySelectorAll('.tab').forEach((btn, i) =>
    btn.classList.toggle('active', names[i] === tab));
  document.querySelectorAll('.tab-content').forEach((c, i) =>
    c.classList.toggle('active', names[i] === tab));
}

// ── File handling ──────────────────────────────────────────
function handleFileUpload(event) {
  const file = event.target.files[0];
  if (file) uploadFile(file, 'fileInfo');
}

function handleDragOver(event) {
  event.preventDefault();
  document.getElementById('dropZone').classList.add('dragover');
}

function handleDragLeave() {
  document.getElementById('dropZone').classList.remove('dragover');
}

function handleDrop(event) {
  event.preventDefault();
  document.getElementById('dropZone').classList.remove('dragover');
  const file = event.dataTransfer.files[0];
  if (file) uploadFile(file, 'dropInfo');
}

function uploadFile(file, infoId) {
  const formData = new FormData();
  formData.append('file', file);
  fetch('/upload_sequence', { method: 'POST', body: formData })
    .then(r => r.json())
    .then(data => {
      document.getElementById('seqInput').value = data.content;
      document.getElementById(infoId).textContent =
        `✅ Loaded: ${file.name}`;
    });
}

// ── Main analysis ──────────────────────────────────────────
async function runAnalysis() {
  const username = document.getElementById('username').value.trim();
  const sequence = document.getElementById('seqInput').value.trim();
  const strand   = document.querySelector('input[name="strand"]:checked')?.value || 'non-template';

  if (!username) { alert('Please enter your username.'); return; }
  if (!sequence)  { alert('Please enter a sequence.');    return; }

  const resultsPanel = document.getElementById('resultsPanel');
  resultsPanel.innerHTML = '<div class="placeholder">Analysing...</div>';

  const response = await fetch('/analyse', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ username, sequence, strand })
  });

  const data = await response.json();

  if (data.error) {
    resultsPanel.innerHTML = `<div class="result-card">
      <div class="result-body"><p style="color:var(--red)">${data.error}</p></div>
    </div>`;
    return;
  }

  resultsPanel.innerHTML = '';

  // Render each step
  renderDetection(data.detection, sequence);

  if (!data.detection.valid) return;

  // Show strand selector only for DNA
  document.getElementById('strandCard').style.display =
    data.detection.type === 'DNA' ? 'block' : 'none';

  renderTranscription(data.transcription, sequence, data.detection.type, strand);
  renderTranslation(data.translation);
  renderPolypeptide(data.polypeptide);
  renderProtein(data.protein);

  // Async DB lookup
  fetchDBLookup(data.protein?.one_letter_seq || '');
}

// ── Render: Detection ──────────────────────────────────────
function renderDetection(det, seq) {
  const card = makeCard('Step 1 — Sequence Detection', '🔍');

  if (!det.valid) {
    card.body.innerHTML = `
      <span class="badge-pill badge-error">❌ INVALID SEQUENCE</span>
      <p style="color:var(--muted);font-size:12px">${det.reason}</p>
      <div class="explanation">The analyser checks every character in your sequence. Valid DNA uses A, T, G, C only. Valid RNA uses A, U, G, C only.</div>
    `;
    return;
  }

  const badgeClass = det.type === 'DNA' ? 'badge-dna' : 'badge-rna';
  const compHTML = Object.entries(det.composition).map(([base, count]) => {
    const colors = { A:'#58a6ff', T:'#f78166', U:'#f78166', G:'#7ee787', C:'#d2a8ff' };
    return `<div class="stat-box"><div class="stat-val" style="color:${colors[base]||'white'}">${count}</div><div class="stat-label">${base}</div></div>`;
  }).join('');

  card.body.innerHTML = `
    <span class="badge-pill ${badgeClass}">✅ ${det.type} DETECTED</span>
    <div class="stats-row">
      ${compHTML}
      <div class="stat-box"><div class="stat-val">${det.gc_content}%</div><div class="stat-label">GC Content</div></div>
      <div class="stat-box"><div class="stat-val">${det.length}</div><div class="stat-label">Length</div></div>
    </div>
    <div class="seq-label">YOUR SEQUENCE</div>
    <div class="seq-box" style="color:#7ee787">${seq}</div>
    <div class="explanation">${det.explanation}</div>
  `;
}

// ── Render: Transcription ──────────────────────────────────
function renderTranscription(trans, seq, seqType, strand) {
  const card = makeCard('Step 2 — Transcription → mRNA', '📝');
  const inputLabel = seqType === 'RNA'
    ? 'YOUR RNA INPUT (already mRNA)'
    : `INPUT — ${strand === 'non-template' ? 'NON-TEMPLATE STRAND' : 'TEMPLATE STRAND'}`;

  card.body.innerHTML = `
    <div class="seq-label">${inputLabel}</div>
    <div class="seq-box" style="color:var(--muted)">${seq}</div>
    <div class="seq-label">mRNA PRODUCED</div>
    <div class="seq-box" style="color:var(--accent)">${trans.mrna}</div>
    <div class="explanation">${trans.explanation}</div>
  `;
}

// ── Render: Translation ────────────────────────────────────
function renderTranslation(trans) {
  const card = makeCard('Step 3 — Translation (Codon Reading)', '⚙️');

  let warningHTML = '';
  if (!trans.found_start) {
    warningHTML = `<p style="color:#d29922;font-size:11px;margin-bottom:8px">⚠️ No AUG start codon found — translating from position 0.</p>`;
  }

  const codonsHTML = trans.codons.map(c => {
    const cls = c.is_start ? 'start' : c.is_stop ? 'stop' : '';
    return `<div class="codon-box ${cls}">
      <div class="codon-seq">${c.codon}</div>
      <div class="codon-aa">${c.amino_acid}</div>
      <div class="codon-tag">${c.is_start ? '▶ START' : c.is_stop ? '⏹ STOP' : ''}</div>
    </div>`;
  }).join('');

  card.body.innerHTML = `
    ${warningHTML}
    <div class="codon-grid">${codonsHTML}</div>
    <div class="explanation">${trans.explanation}</div>
  `;
}

// ── Render: Polypeptide ────────────────────────────────────
function renderPolypeptide(poly) {
  const card = makeCard('Step 4 — Polypeptide Chain (Amino Acids)', '🔗');

  if (!poly.chain || poly.chain.length === 0) {
    card.body.innerHTML = `<p style="color:var(--red)">No amino acids produced from this sequence.</p>`;
    return;
  }

  const chainHTML = poly.chain.map((aa, i) => `
    <span class="aa-pill">
      <span class="aa-name">${aa.name}</span>
      <span class="aa-abbr"> · ${aa.three} · ${aa.one}</span>
    </span>
    ${i < poly.chain.length - 1 ? '<span class="chain-arrow">→</span>' : ''}
  `).join('');

  card.body.innerHTML = `
    <p style="color:var(--muted);font-size:12px;margin-bottom:8px">
      ${poly.total} amino acid(s) · ${poly.unique_types} unique type(s)
    </p>
    <div class="aa-chain">${chainHTML}</div>
    <div class="explanation">${poly.explanation}</div>
  `;
}

// ── Render: Protein ────────────────────────────────────────
function renderProtein(prot) {
  const card = makeCard('Step 5 — Protein Characterisation & Database Lookup', '🧪');

  if (!prot) {
    card.body.innerHTML = `<p style="color:var(--red)">No protein could be produced.</p>`;
    return;
  }

  const props = [
    ['Total amino acids',  prot.total],
    ['Unique types',       prot.unique_types],
    ['Charge character',   prot.charge],
    ['Most common AA',     `${prot.most_common[0]} (×${prot.most_common[1]})`],
    ['Hydrophobic AAs',    prot.hydrophobic_count],
    ['Acidic AAs',         prot.acidic_count],
    ['Basic AAs',          prot.basic_count],
  ];

  const propsHTML = props.map(([k, v]) => `
    <div class="prop-box">
      <div class="prop-key">${k}</div>
      <div class="prop-val">${v}</div>
    </div>
  `).join('');

  card.body.innerHTML = `
    <div class="seq-label">ONE-LETTER PROTEIN SEQUENCE</div>
    <div class="seq-box" style="color:var(--purple)">${prot.one_letter_seq}</div>
    <div class="protein-props">${propsHTML}</div>
    <div class="explanation">${prot.explanation}</div>
    <hr style="border-color:var(--border);margin:14px 0"/>
    <div class="seq-label" style="margin-bottom:8px">🔬 UNIPROT DATABASE RESULTS</div>
    <div id="dbResultsBox"><p style="color:var(--muted);font-size:11px">Querying UniProt...</p></div>
  `;
}

// ── Database lookup (async, fills in after render) ─────────
async function fetchDBLookup(oneLetterSeq) {
  const box = document.getElementById('dbResultsBox');
  if (!box) return;

  try {
    const res  = await fetch('/db_lookup', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ one_letter_seq: oneLetterSeq })
    });
    const data = await res.json();

    if (!data.success || !data.results || data.results.length === 0) {
      box.innerHTML = `
        <div class="db-entry">
          <div class="db-name">No close UniProt matches found</div>
          <div class="db-func">Sequence may be too short or synthetic. Try searching manually:</div>
          <a class="db-link" href="https://blast.ncbi.nlm.nih.gov" target="_blank">→ NCBI BLAST ↗</a>
          <a class="db-link" href="https://www.uniprot.org" target="_blank" style="margin-left:16px">→ UniProt ↗</a>
        </div>`;
      return;
    }

    box.innerHTML = data.results.map(r => `
      <div class="db-entry">
        <div class="db-name">${r.name}</div>
        <div class="db-org">🧬 ${r.organism} · Accession: ${r.accession}</div>
        <div class="db-func">${r.function}</div>
        ${r.url ? `<a class="db-link" href="${r.url}" target="_blank">→ View on UniProt ↗</a>` : ''}
      </div>
    `).join('');

  } catch (e) {
    box.innerHTML = `<p style="color:var(--muted);font-size:11px">Database lookup failed. Check your internet connection.</p>`;
  }
}

// ── History modal ──────────────────────────────────────────
async function openHistory() {
  document.getElementById('historyModal').style.display = 'flex';
  const res     = await fetch('/history');
  const records = await res.json();

  const rowsHTML = records.map(r => `
    <tr>
      <td>${r.id}</td>
      <td>${r.username}</td>
      <td>${r.seq_type}</td>
      <td style="font-family:monospace">${r.input_seq}</td>
      <td style="font-family:monospace">${r.protein_seq}</td>
      <td>${r.timestamp}</td>
      <td>
        <button onclick="deleteRecord(${r.id}, this)"
          style="background:#da3633;border:none;color:white;padding:3px 8px;border-radius:4px;cursor:pointer;font-size:11px">
          Delete
        </button>
      </td>
    </tr>
  `).join('');

  document.getElementById('historyContent').innerHTML = `
    <table class="history-table">
      <thead>
        <tr>
          <th>ID</th><th>Username</th><th>Type</th><th>Input Seq</th>
          <th>Protein</th><th>Timestamp</th><th>Action</th>
        </tr>
      </thead>
      <tbody>${rowsHTML}</tbody>
    </table>
  `;
}

function closeHistory() {
  document.getElementById('historyModal').style.display = 'none';
}

async function deleteRecord(id, btn) {
  if (!confirm(`Delete record ${id}?`)) return;
  await fetch(`/delete/${id}`, { method: 'DELETE' });
  btn.closest('tr').remove();
}

// ── Card helper ────────────────────────────────────────────
function makeCard(title, icon) {
  const resultsPanel = document.getElementById('resultsPanel');
  const card = document.createElement('div');
  card.className = 'result-card';
  card.innerHTML = `
    <div class="result-header">
      <span style="font-size:18px">${icon}</span>
      <div>
        <h3>${title}</h3>
      </div>
    </div>
    <div class="result-body"></div>
  `;
  resultsPanel.appendChild(card);
  return { card, body: card.querySelector('.result-body') };
}