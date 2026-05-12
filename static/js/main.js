/* Protein Interaction Network Analyzer */

const NODE_TYPE_COLORS = {
  protein:      '#6c63ff',
  lipid:        '#ff922b',
  ligand:       '#ff6b6b',
  cofactor:     '#6bcb77',
  carbohydrate: '#ffd93d',
  other:        '#74c0fc',
};

const COMMUNITY_PALETTE = [
  '#6c63ff','#00d4aa','#ff6b6b','#ffd93d','#6bcb77',
  '#4d96ff','#ff922b','#cc5de8','#20c997','#f06595',
  '#a9e34b','#74c0fc','#e599f7','#63e6be','#ffa94d',
];

let cy = null;
let allNodes = [];
let currentColorMode = 'node_type';
let nodeDataMap = {};

// ─── Init Cytoscape ───────────────────────────────────────────────────────────
function initCy(elements) {
  if (cy) cy.destroy();
  cy = window.cytoscape({
    container: document.getElementById('cy'),
    elements,
    style: cyStyle(),
    layout: layoutConfig('cose'),
    minZoom: 0.05,
    maxZoom: 10,
  });
  cy.on('tap', 'node', onNodeClick);
  cy.on('tap', function(e) { if (e.target === cy) clearHighlight(); });
}

function layoutConfig(name) {
  const base = { name, animate: true, animationDuration: 600 };
  if (name === 'cose') {
    return { ...base, randomize: false, nodeRepulsion: 6000, idealEdgeLength: 50, numIter: 1000, fit: true };
  }
  return { ...base, fit: true, padding: 40 };
}

function cyStyle() {
  return [
    {
      selector: 'node',
      style: {
        'label': 'data(label)',
        'width': 'mapData(degree, 1, 30, 18, 55)',
        'height': 'mapData(degree, 1, 30, 18, 55)',
        'font-size': '9px',
        'color': '#e8eaf6',
        'text-valign': 'center',
        'text-halign': 'center',
        'background-color': NODE_TYPE_COLORS.protein,
        'border-width': 1.5,
        'border-color': 'rgba(255,255,255,0.15)',
        'text-outline-width': 2,
        'text-outline-color': '#0f1117',
      }
    },
    {
      selector: 'edge',
      style: {
        'width': 'mapData(weight, 0, 1, 0.5, 4)',
        'line-color': 'rgba(108,99,255,0.25)',
        'curve-style': 'bezier',
        'opacity': 0.6,
      }
    },
    { selector: 'node.dimmed', style: { 'opacity': 0.15 } },
    { selector: 'edge.dimmed', style: { 'opacity': 0.04 } },
    { selector: 'node.highlighted', style: { 'border-color': '#ffd93d', 'border-width': 3, 'opacity': 1 } },
    { selector: 'edge.highlighted', style: { 'line-color': '#ffd93d', 'width': 3, 'opacity': 1 } },
    { selector: 'node.path-node', style: { 'border-color': '#00d4aa', 'border-width': 4 } },
    { selector: 'edge.path-edge', style: { 'line-color': '#00d4aa', 'width': 4, 'opacity': 1 } },
    { selector: 'node.hub', style: { 'border-color': '#ffb347', 'border-width': 3 } },
  ];
}

// ─── Node type color assignment ───────────────────────────────────────────────
function colorNodes(mode) {
  currentColorMode = mode;
  document.querySelectorAll('[data-color]').forEach(b => b.classList.remove('active-filter'));
  document.querySelector(`[data-color="${mode}"]`)?.classList.add('active-filter');
  if (!cy) return;

  if (mode === 'node_type') {
    cy.nodes().forEach(n => {
      const t = n.data('node_type') || 'other';
      n.style('background-color', NODE_TYPE_COLORS[t] || NODE_TYPE_COLORS.other);
    });
  } else if (mode === 'community') {
    cy.nodes().forEach(n => {
      const c = n.data('community') ?? 0;
      n.style('background-color', COMMUNITY_PALETTE[c % COMMUNITY_PALETTE.length]);
    });
  } else if (mode === 'degree') {
    const max = Math.max(...cy.nodes().map(n => n.data('degree')), 1);
    cy.nodes().forEach(n => n.style('background-color', heatColor(n.data('degree') / max)));
  } else if (mode === 'pagerank') {
    const vals = cy.nodes().map(n => n.data('centrality'));
    const max = Math.max(...vals, 0.000001);
    cy.nodes().forEach(n => n.style('background-color', heatColor(n.data('centrality') / max)));
  }
}

function heatColor(t) {
  const r = Math.round(77 + (255 - 77) * t);
  const g = Math.round(150 * (1 - t));
  const b = Math.round(255 * (1 - t));
  return `rgb(${r},${Math.max(0,g)},${Math.max(0,b)})`;
}

// ─── Node click ───────────────────────────────────────────────────────────────
function onNodeClick(e) {
  const node = e.target;
  cy.elements().removeClass('highlighted dimmed path-node path-edge');
  node.addClass('highlighted');
  node.neighborhood().addClass('highlighted');
  cy.elements().not(node.neighborhood().union(node)).addClass('dimmed');

  const d = node.data();
  const nd = nodeDataMap[d.id] || {};
  const typeColor = NODE_TYPE_COLORS[d.node_type] || NODE_TYPE_COLORS.other;
  const hubBadge = nd.hub ? `<span class="hub-badge">HUB</span>` : '';
  const typeBadge = `<span class="type-tag" style="background:${typeColor}20;color:${typeColor}">${d.node_type || 'protein'}</span>`;

  const rows = [
    ['Residue', d.resname || d.id],
    ['Residue ID', d.resid ?? '—'],
    ['Chain', d.chain || '—'],
    ['Degree', d.degree],
    ['Heavy atoms', d.n_heavy_atoms || '—'],
    ['Betweenness', nd.betweenness_centrality ?? '—'],
    ['Closeness', nd.closeness_centrality ?? '—'],
    ['PageRank', nd.pagerank ?? '—'],
  ].map(([k, v]) => `<div class="info-row"><span class="info-key">${k}</span><span class="info-val">${v}</span></div>`).join('');

  document.getElementById('nodeInfo').innerHTML = `
    <div class="node-info-card">
      <div class="protein-name">${d.id}${hubBadge}${typeBadge}</div>
      ${rows}
    </div>`;
}

function clearHighlight() {
  if (!cy) return;
  cy.elements().removeClass('highlighted dimmed path-node path-edge');
  document.getElementById('nodeInfo').innerHTML = '<span class="node-info-placeholder">Click a node to see details</span>';
}

// ─── Load network ─────────────────────────────────────────────────────────────
async function loadNetwork() {
  toast('Rendering network…');
  try {
    const res = await fetch('/api/network');
    const data = await res.json();
    if (data.error) { toast(data.error, 'error'); return; }

    document.getElementById('graphMsg').classList.add('hidden');
    initCy(data.elements);
    colorNodes(currentColorMode);

    const s = data.stats;
    document.getElementById('statNodes').textContent = s.nodes;
    document.getElementById('statEdges').textContent = s.edges;
    document.getElementById('statDensity').textContent = s.density;
    document.getElementById('statAvgDeg').textContent = s.avg_degree;
    document.getElementById('statCC').textContent = s.connected_components;
  } catch (err) {
    toast('Failed to render network: ' + err, 'error');
  }
}

// ─── Dataset loading ──────────────────────────────────────────────────────────
async function loadDataset(name) {
  toast(`Loading ${name}…`);
  try {
    const res = await fetch('/api/load-dataset', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ name }),
    });
    const data = await res.json();
    if (data.error) { toast(data.error, 'error'); return; }
    toast(data.message, 'success');
    await loadNetwork();
    await loadCentrality();
    fetchNodes();
  } catch (err) {
    toast('Load failed: ' + err, 'error');
  }
}

// ─── Centrality tab ───────────────────────────────────────────────────────────
async function loadCentrality() {
  const wrap = document.getElementById('centralityTable');
  wrap.innerHTML = '<span style="color:var(--text-muted);font-size:12px">Loading…</span>';
  try {
    const res = await fetch('/api/centrality');
    const data = await res.json();
    if (data.error) { wrap.innerHTML = `<span class="error-msg">${data.error}</span>`; return; }

    nodeDataMap = {};
    data.proteins.forEach(p => {
      nodeDataMap[p.protein] = p;
      p.hub = p.degree >= data.hub_threshold;
    });

    if (cy) {
      cy.nodes().forEach(n => {
        if (nodeDataMap[n.id()]?.hub) n.addClass('hub'); else n.removeClass('hub');
      });
    }

    let sortKey = 'degree', sortDir = -1;

    function renderTable(proteins) {
      wrap.innerHTML = `<table>
        <thead><tr>
          <th data-k="protein">Node</th>
          <th data-k="degree">Deg</th>
          <th data-k="betweenness_centrality">Btw</th>
          <th data-k="pagerank">PR</th>
        </tr></thead>
        <tbody>${proteins.map(p => {
          const typeColor = NODE_TYPE_COLORS[nodeDataMap[p.protein]?.node_type] || NODE_TYPE_COLORS.other;
          const typeDot = `<span style="display:inline-block;width:7px;height:7px;border-radius:50%;background:${typeColor};margin-right:3px;vertical-align:middle"></span>`;
          return `<tr>
            <td title="${p.protein}">${typeDot}${p.protein}${p.hub ? '<span class="hub-badge">H</span>' : ''}</td>
            <td>${p.degree}</td>
            <td>${p.betweenness_centrality}</td>
            <td>${p.pagerank}</td>
          </tr>`;
        }).join('')}</tbody>
      </table>`;
      wrap.querySelectorAll('th[data-k]').forEach(th => {
        th.addEventListener('click', () => {
          const k = th.dataset.k;
          if (sortKey === k) sortDir *= -1; else { sortKey = k; sortDir = -1; }
          const sorted = [...proteins].sort((a, b) => {
            const av = a[k], bv = b[k];
            return typeof av === 'string' ? av.localeCompare(bv) * sortDir : (av - bv) * sortDir;
          });
          renderTable(sorted);
        });
      });
    }
    renderTable(data.proteins);
  } catch (err) {
    wrap.innerHTML = `<span class="error-msg">Error: ${err}</span>`;
  }
}

// ─── Shortest path ────────────────────────────────────────────────────────────
async function findPath() {
  const src = document.getElementById('pathSource').value.trim();
  const tgt = document.getElementById('pathTarget').value.trim();
  if (!src || !tgt) { toast('Enter both source and target', 'error'); return; }

  const res = await fetch(`/api/shortest-path?source=${encodeURIComponent(src)}&target=${encodeURIComponent(tgt)}`);
  const data = await res.json();
  const el = document.getElementById('pathResult');

  if (data.error) { el.innerHTML = `<div class="error-msg">${data.error}</div>`; return; }

  el.innerHTML = `
    <div class="path-meta">Length: <strong>${data.length}</strong> hop${data.length !== 1 ? 's' : ''}</div>
    <div class="path-chain">
      ${data.path.map((p, i) => `
        <span class="path-node" data-protein="${p}">${p}</span>
        ${i < data.path.length - 1 ? '<span class="path-arrow">→</span>' : ''}
      `).join('')}
    </div>`;

  el.querySelectorAll('.path-node').forEach(btn => {
    btn.addEventListener('click', () => {
      if (cy) {
        const n = cy.getElementById(btn.dataset.protein);
        if (n.length) cy.animate({ fit: { eles: n.neighborhood().union(n), padding: 60 }, duration: 400 });
      }
    });
  });

  highlightPath(data.path);
}

function highlightPath(path) {
  if (!cy) return;
  cy.elements().removeClass('path-node path-edge highlighted dimmed');
  const pathSet = new Set(path);
  cy.nodes().forEach(n => pathSet.has(n.id()) ? n.addClass('path-node') : n.addClass('dimmed'));
  for (let i = 0; i < path.length - 1; i++) {
    cy.edges(`[source="${path[i]}"][target="${path[i+1]}"], [source="${path[i+1]}"][target="${path[i]}"]`)
      .addClass('path-edge').removeClass('dimmed');
  }
}

// ─── Community detection ──────────────────────────────────────────────────────
async function detectCommunities() {
  const method = document.getElementById('communityMethod').value;
  const el = document.getElementById('communityResult');
  el.innerHTML = '<span style="color:var(--text-muted);font-size:12px">Running…</span>';

  const res = await fetch(`/api/communities?method=${method}`);
  const data = await res.json();

  if (data.error) { el.innerHTML = `<div class="error-msg">${data.error}</div>`; return; }

  el.innerHTML = `<div class="community-meta">
    <strong>${data.method}</strong> &nbsp;·&nbsp;
    <strong>${data.num_communities}</strong> communities &nbsp;·&nbsp;
    modularity <strong>${data.modularity}</strong>
  </div>` + data.communities.map(c => `
    <div class="community-card" style="border-color:${COMMUNITY_PALETTE[c.id % COMMUNITY_PALETTE.length]}">
      <div class="c-title" style="color:${COMMUNITY_PALETTE[c.id % COMMUNITY_PALETTE.length]}">
        Module ${c.id + 1} <span style="font-weight:400;color:var(--text-muted)">(${c.size} nodes)</span>
      </div>
      <div class="c-proteins">${c.proteins.join(', ')}</div>
    </div>`).join('');

  if (cy) {
    const partitionMap = {};
    data.communities.forEach(c => c.proteins.forEach(p => { partitionMap[p] = c.id; }));
    cy.nodes().forEach(n => n.data('community', partitionMap[n.id()] ?? 0));
    colorNodes('community');
  }
}

// ─── Autocomplete ─────────────────────────────────────────────────────────────
function setupAutocomplete(inputId, listId) {
  const input = document.getElementById(inputId);
  const list = document.getElementById(listId);
  input.addEventListener('input', () => {
    const q = input.value.trim().toLowerCase();
    list.innerHTML = '';
    if (!q) { list.classList.remove('open'); return; }
    const matches = allNodes.filter(p => p.toLowerCase().includes(q)).slice(0, 10);
    if (!matches.length) { list.classList.remove('open'); return; }
    matches.forEach(p => {
      const item = document.createElement('div');
      item.className = 'ac-item';
      item.textContent = p;
      item.addEventListener('mousedown', () => { input.value = p; list.classList.remove('open'); });
      list.appendChild(item);
    });
    list.classList.add('open');
  });
  input.addEventListener('blur', () => setTimeout(() => list.classList.remove('open'), 150));
}

// ─── Fetch node list for autocomplete ────────────────────────────────────────
async function fetchNodes() {
  const res = await fetch('/api/proteins');
  const data = await res.json();
  allNodes = data.proteins || [];
}

// ─── Toast ────────────────────────────────────────────────────────────────────
function toast(msg, type = '') {
  let el = document.querySelector('.toast');
  if (!el) { el = document.createElement('div'); el.className = 'toast'; document.body.appendChild(el); }
  el.textContent = msg;
  el.className = `toast ${type}`;
  void el.offsetWidth;
  el.classList.add('show');
  clearTimeout(el._t);
  el._t = setTimeout(() => el.classList.remove('show'), 3000);
}

// ─── Wire up events ───────────────────────────────────────────────────────────
document.addEventListener('DOMContentLoaded', () => {
  // Tabs
  document.querySelectorAll('.tab-btn').forEach(btn => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
      document.querySelectorAll('.tab-panel').forEach(p => p.classList.remove('active'));
      btn.classList.add('active');
      document.getElementById(`tab-${btn.dataset.tab}`).classList.add('active');
      if (btn.dataset.tab === 'centrality') loadCentrality();
    });
  });

  // Dataset load button
  document.getElementById('loadDatasetBtn').addEventListener('click', () => {
    const name = document.getElementById('datasetSelect').value;
    loadDataset(name);
  });

  // Default load button on splash screen
  document.getElementById('loadDefaultBtn').addEventListener('click', () => {
    document.getElementById('datasetSelect').value = 'pen';
    loadDataset('pen');
  });

  // Upload pair
  document.getElementById('uploadPairBtn').addEventListener('click', async () => {
    const nodesFile = document.getElementById('nodesInput').files[0];
    const edgesFile = document.getElementById('edgesInput').files[0];
    if (!nodesFile || !edgesFile) { toast('Select both nodes and edges CSV files first', 'error'); return; }
    const fd = new FormData();
    fd.append('nodes', nodesFile);
    fd.append('edges', edgesFile);
    const res = await fetch('/api/upload-pair', { method: 'POST', body: fd });
    const data = await res.json();
    if (data.error) { toast(data.error, 'error'); return; }
    toast(data.message, 'success');
    await loadNetwork();
    await loadCentrality();
    fetchNodes();
  });

  // Layout buttons
  document.querySelectorAll('[data-layout]').forEach(btn => {
    btn.addEventListener('click', () => {
      if (!cy) return;
      cy.layout(layoutConfig(btn.dataset.layout)).run();
    });
  });

  // Color mode buttons
  document.querySelectorAll('[data-color]').forEach(btn => {
    btn.addEventListener('click', () => colorNodes(btn.dataset.color));
  });

  // Shortest path
  document.getElementById('findPathBtn').addEventListener('click', findPath);
  ['pathSource', 'pathTarget'].forEach(id => {
    document.getElementById(id).addEventListener('keydown', e => { if (e.key === 'Enter') findPath(); });
  });

  // Community detection
  document.getElementById('detectCommBtn').addEventListener('click', detectCommunities);

  // Autocomplete
  setupAutocomplete('pathSource', 'acSource');
  setupAutocomplete('pathTarget', 'acTarget');

  // Theme toggle
  const themeToggle = document.getElementById('themeToggle');
  const savedTheme = localStorage.getItem('theme');
  if (savedTheme === 'light') { document.body.classList.add('light'); themeToggle.checked = true; }
  themeToggle.addEventListener('change', () => {
    document.body.classList.toggle('light', themeToggle.checked);
    localStorage.setItem('theme', themeToggle.checked ? 'light' : 'dark');
  });
});

// ── Convert Tab ───────────────────────────────────────────────────────────────

async function refreshSavedNetworks() {
  const container = document.getElementById('savedNetworksList');
  if (!container) return;
  container.textContent = 'Loading…';
  try {
    const res  = await fetch('/api/saved-networks');
    const data = await res.json();
    if (!data.networks.length) {
      container.textContent = 'No saved networks yet.';
      return;
    }
    container.innerHTML = data.networks.map(net => `
      <div style="display:flex;justify-content:space-between;align-items:center;
                  background:var(--surface2);border:1px solid var(--border);
                  border-radius:6px;padding:7px 10px;margin-bottom:6px;">
        <span style="font-weight:600;color:var(--text)">${net.name}</span>
        <button class="btn btn-sm" data-network="${net.name}">Load</button>
      </div>
    `).join('');
  } catch (err) {
    container.textContent = 'Failed to load list.';
  }
}

async function loadSavedNetwork(name) {
  try {
    const res  = await fetch('/api/load-saved-network', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ name }),
    });
    const data = await res.json();
    if (data.error) {
      toast(data.error, 'error');
    } else {
      toast(`Loaded "${name}" — ${data.nodes} nodes, ${data.edges} edges`, 'success');
      await loadNetwork();
      await loadCentrality();
      fetchNodes();
    }
  } catch (err) {
    toast('Failed to load network.', 'error');
  }
}

function setProgress(pct, label) {
  const bar   = document.getElementById('convertProgressBar');
  const text  = document.getElementById('convertProgressText');
  const wrap  = document.getElementById('convertProgressWrap');
  if (!bar || !text || !wrap) return;
  wrap.style.display = pct >= 0 ? 'block' : 'none';
  bar.style.width    = Math.min(100, Math.max(0, pct)) + '%';
  text.textContent   = label || `${pct}%`;
}

async function pollJob(jobId, statusEl, convertBtn) {
  const poll = setInterval(async () => {
    try {
      const res  = await fetch(`/api/convert/status/${jobId}`);
      const job  = await res.json();

      setProgress(job.progress || 0, job.message || '');
      statusEl.textContent = job.message || '';

      if (job.status === 'done') {
        clearInterval(poll);
        convertBtn.disabled = false;
        const r = job.result;
        const s = r.summary;
        setProgress(100, 'Done!');
        statusEl.innerHTML =
          `✅ <strong>${r.network_name}</strong> saved.<br>` +
          `Nodes: ${s.n_nodes} · Edges: ${s.n_edges} · Frames: ${s.n_frames}<br>` +
          `Skipped adjacent: ${s.skipped_adjacent} · Low freq: ${s.skipped_low_freq}`;
        toast(`Converted "${r.network_name}" — loaded into viewer.`, 'success');
        await loadNetwork();
        await loadCentrality();
        fetchNodes();
        refreshSavedNetworks();
      } else if (job.status === 'error') {
        clearInterval(poll);
        convertBtn.disabled = false;
        setProgress(-1);
        statusEl.textContent = '❌ ' + job.message;
        toast(job.message, 'error');
      }
    } catch (err) {
      clearInterval(poll);
      convertBtn.disabled = false;
      statusEl.textContent = '❌ Polling failed: ' + err.message;
    }
  }, 800);
}

(function setupConvertTab() {
  const pdbInput   = document.getElementById('pdbInput');
  const xtcInput   = document.getElementById('xtcInput');
  const convertBtn = document.getElementById('convertBtn');
  const refreshBtn = document.getElementById('refreshNetworksBtn');
  const netList    = document.getElementById('savedNetworksList');

  if (!pdbInput || !xtcInput || !convertBtn || !netList) return;

  pdbInput.addEventListener('change', function () {
    document.getElementById('pdbLabel').textContent = this.files[0]?.name || 'No file chosen';
  });
  xtcInput.addEventListener('change', function () {
    document.getElementById('xtcLabel').textContent = this.files[0]?.name || 'No file chosen';
  });

  convertBtn.addEventListener('click', async () => {
    const pdbFile  = pdbInput.files[0];
    const xtcFile  = xtcInput.files[0];
    const name     = document.getElementById('convertName').value.trim() || 'Network';
    const statusEl = document.getElementById('convertStatus');

    if (!pdbFile) { toast('Please choose a .pdb file.', 'error'); return; }
    if (!xtcFile) { toast('Please choose a .xtc file.', 'error'); return; }

    const fd = new FormData();
    fd.append('pdb', pdbFile);
    fd.append('xtc', xtcFile);
    fd.append('network_name', name);

    convertBtn.disabled      = true;
    statusEl.textContent     = 'Uploading files…';
    setProgress(0, 'Starting…');

    try {
      const res  = await fetch('/api/convert', { method: 'POST', body: fd });
      const data = await res.json();
      if (data.error) {
        convertBtn.disabled  = false;
        statusEl.textContent = '❌ ' + data.error;
        setProgress(-1);
        toast(data.error, 'error');
      } else {
        statusEl.textContent = 'Conversion started…';
        pollJob(data.job_id, statusEl, convertBtn);
      }
    } catch (err) {
      convertBtn.disabled  = false;
      statusEl.textContent = '❌ Upload failed: ' + err.message;
      setProgress(-1);
      toast('Upload failed.', 'error');
    }
  });

  refreshBtn?.addEventListener('click', refreshSavedNetworks);

  netList.addEventListener('click', async (e) => {
    const btn = e.target.closest('[data-network]');
    if (!btn) return;
    await loadSavedNetwork(btn.dataset.network);
  });

  refreshSavedNetworks();
})();