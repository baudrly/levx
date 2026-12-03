import { renderDecay } from './decay.js';
import { Heatmap } from './heatmap.js';
import { Assembly, Layout, MISSING, formatBp } from './layout.js';
import { PeriodMap } from './periods.js';
import { Pool, computeRows } from './pool.js';

const $ = (id) => document.getElementById(id);
const WORKERS = Math.min(navigator.hardwareConcurrency || 4, 8);
const RELIEF_SIDE = 256;
const FOLD_LANDMARKS = 300;
const LINKED_BLOCKS = 40;
const REPEAT_FIELDS = 8;
const PERIOD_SETTINGS = { minIdentity: 0.7, bins: 320, shiftsInGrids: 400 };
const BLOCK_FIELDS = 12;
const CAPTIONS = {
    map: 'Scroll to zoom, drag to pan, double-click to see everything.',
    relief: 'Height and colour follow similarity in the region shown on the map. Drag to orbit, scroll to zoom.',
    fold: 'The sequence as a chain, folded so that loci with similar sequence touch. Amber lines join the largest repeat blocks.',
    periods:
        'Each column is a locus; a bright mark at height s means its window occurs again s bp downstream, measured to the base pair. ' +
        'A tandem array draws a ladder at its unit length and multiples. Bars on the right count loci recurring at each shift.',
};

const heatmap = new Heatmap($('map'));
const periodMap = new PeriodMap($('periods'));
const state = {
    pool: new Pool(WORKERS),
    source: null,
    info: null,
    layout: null,
    assembly: null,
    analysis: null,
    display: null,
    fold: null,
    /** `undefined` until scanned, `null` if the scan was not possible. */
    periods: undefined,
    colormaps: {},
    view: 'map',
    scene: null,
    run: 0,
};

// ---------- small helpers ----------

function parseBp(text) {
    const match = /^([\d.]+)\s*([kmg]?)b?p?$/i.exec(text.trim().replace(/[,_\s]/g, ''));
    if (/^(inf|infinity|max|\*)$/i.test(text.trim())) return Infinity;
    if (!match) throw new Error(`"${text}" is not a length in bp (try 500, 20k or 1.5M)`);
    return Math.round(parseFloat(match[1]) * { '': 1, k: 1e3, m: 1e6, g: 1e9 }[match[2].toLowerCase()]);
}

const compactBp = (bp) => (Number.isFinite(bp) ? formatBp(bp, 6).replace(/ (\w)b$/, '$1').replace(' bp', '') : 'inf');
const count = (value) => value.toLocaleString('en-US');
const percent = (value) => `${(value * 100).toFixed(1)}%`;

function setStatus(text, isError = false) {
    $('status').textContent = text;
    $('status').classList.toggle('error', isError);
}

function setProgress(fraction) {
    $('progress').firstElementChild.style.width = `${fraction * 100}%`;
    $('progress').setAttribute('aria-valuenow', Math.round(fraction * 100));
}

function download(name, parts, type = 'application/octet-stream') {
    const link = document.createElement('a');
    link.href = URL.createObjectURL(parts instanceof Blob ? parts : new Blob(parts, { type }));
    link.download = name;
    link.click();
    setTimeout(() => URL.revokeObjectURL(link.href), 10_000);
}

/** Display level that half of the computed cells fall below: the background. */
function backgroundLevel(bytes) {
    const histogram = new Uint32Array(256);
    const stride = Math.max(1, Math.floor(bytes.length / 2_000_000));
    for (let k = 0; k < bytes.length; k += stride) histogram[bytes[k]]++;
    const half = (histogram.reduce((sum, c) => sum + c, 0) - histogram[0]) / 2;
    let seen = 0;
    const median = histogram.findIndex((c, level) => level > 0 && (seen += c) > half);
    return Math.min(Math.max(median, 1), 250);
}

function setContrast(low, high) {
    $('low').value = low;
    $('high').value = high;
    heatmap.setContrast(low, high);
}

// ---------- input ----------

async function loadSource(source, label) {
    $('run').disabled = true;
    setStatus(`Reading ${label}…`);
    try {
        const info = await state.pool.all('load', { source });
        info.total = info.lengths.reduce((sum, length) => sum + length, 0);
        Object.assign(state, { source, info, label });
        const longest = Math.max(...info.lengths);
        $('source-note').textContent =
            `${label}: ${count(info.names.length)} sequence${info.names.length > 1 ? 's' : ''}, ${formatBp(info.total)}` +
            (info.names.length > 1 ? `, longest ${formatBp(longest)}` : '');
        await suggest();
        $('run').disabled = false;
        setStatus('');
        return true;
    } catch (error) {
        setStatus(`Could not read ${label}: ${error.message}`, true);
        return false;
    }
}

async function suggest() {
    const { params } = await state.pool.call(0, 'suggest', { total: state.info.total, target: +$('points').value });
    $('grid').value = params[0];
    const tiers = [];
    for (let k = 1; k < params.length; k += 2) tiers.push(`${compactBp(params[k])}:${params[k + 1]}`);
    $('tiers').value = tiers.join(', ');
    describePlan();
}

function readParams() {
    const grid = parseBp($('grid').value);
    const tiers = $('tiers').value.split(',').map((tier) => {
        const [separation, window, extra] = tier.split(':');
        if (window === undefined || extra !== undefined) throw new Error(`"${tier.trim()}" should look like separation:window`);
        return [parseBp(separation), parseBp(window)];
    });
    if (!(grid >= 1) || tiers.some(([, window]) => !(window >= 1))) throw new Error('grid and windows must be at least 1 bp');
    tiers[tiers.length - 1][0] = Infinity;
    return { grid, tiers, both: $('both').checked, trans: $('trans').checked, local: $('local').checked };
}

/** Number of grid points the current settings give, mirroring the engine's layout. */
function describePlan() {
    $('points-out').textContent = `about ${count(+$('points').value)}`;
    if (!state.info) return;
    try {
        const { grid, tiers, both, trans, local } = readParams();
        const longest = Math.max(...tiers.map(([, window]) => window));
        const span = local ? grid + longest - 1 : longest;
        const points = state.info.lengths.map((length) => (length < span ? 0 : Math.floor((length - span) / grid) + 1));
        const n = points.reduce((sum, p) => sum + p, 0);
        const pairs = trans ? (n * (n - 1)) / 2 : points.reduce((sum, p) => sum + (p * (p - 1)) / 2, 0);
        $('plan').textContent =
            n > heatmap.maxSize
                ? `${count(n)} points is more than this browser can draw (${count(heatmap.maxSize)}). Use a coarser grid.`
                : `${count(n)} points every ${formatBp(grid)}, ${count(pairs * (both ? 2 : 1))} comparisons.`;
        $('plan').classList.toggle('error', n > heatmap.maxSize || n < 2);
    } catch (error) {
        $('plan').textContent = error.message;
        $('plan').classList.add('error');
    }
}

// ---------- computation ----------

async function run() {
    const id = ++state.run;
    const stale = () => id !== state.run;
    let params;
    try {
        params = readParams();
        const { n, offsets } = await state.pool.all('configure', params);
        if (n > heatmap.maxSize) throw new Error(`${count(n)} grid points is more than this browser can draw; use a coarser grid`);
        state.layout = new Layout(params, offsets, state.info.names);
    } catch (error) {
        if (!stale()) setStatus(error.message, true);
        return;
    }
    const { layout } = state;
    const assembly = (state.assembly = new Assembly(layout));
    Object.assign(state, { analysis: null, display: null, fold: null, periods: undefined });
    heatmap.setLayout(layout);
    heatmap.setBytes(assembly.bytes, false);
    renderReadout(null);
    renderRepeats();
    $('run').hidden = true;
    $('stop').hidden = false;

    const started = performance.now();
    const cells = (layout.n * (layout.n - 1)) / 2;
    let done = 0;
    let lastPaint = 0;
    try {
        await computeRows(state.pool, layout.n, (from, to, rows) => {
            if (stale()) return;
            assembly.scatter(from, to, rows);
            for (let i = from; i < to; i++) done += layout.n - i - 1;
            setProgress(done / cells);
            setStatus(`Comparing loci: ${Math.round((100 * done) / cells)}%`);
            if (performance.now() - lastPaint > 180) {
                setContrast(backgroundLevel(assembly.bytes), 255);
                heatmap.setBytes(assembly.bytes, false);
                lastPaint = performance.now();
            }
        });
        if (stale()) return;
        setStatus('Summarising…');
        const matrix = assembly.matrix.slice();
        const corrected = $('scale').value === 'corrected';
        const analysis = await state.pool.call(0, 'analyse', { matrix, corrected }, [matrix.buffer]);
        if (stale()) return;
        const [gc, repeats] = [analysis.tracks.subarray(0, layout.n), analysis.tracks.subarray(layout.n)];
        const known = gc.filter((v) => !Number.isNaN(v));
        state.analysis = {
            medians: analysis.medians,
            blocks: analysis.blocks,
            tracks: {
                gc,
                repeats,
                gcMin: known.reduce((a, b) => Math.min(a, b), 1),
                gcMax: known.reduce((a, b) => Math.max(a, b), 0),
                repeatsMax: Math.max(repeats.reduce((a, b) => Math.max(a, b), 0), 1e-6),
            },
        };
        showDisplay(analysis.display);
        heatmap.setTracks(state.analysis.tracks);
        const bins = [];
        for (let k = 0; k < analysis.decay.length; k += 3) bins.push(Array.from(analysis.decay.subarray(k, k + 3)));
        renderDecay($('decay'), bins, layout.tiers);
        renderBlocks();
        const seconds = (performance.now() - started) / 1000;
        const comparisons = layout.pairs * (layout.both ? 2 : 1);
        setStatus(`${count(layout.n)} × ${count(layout.n)} map in ${seconds.toFixed(1)} s on ${state.pool.size} threads (${(comparisons / seconds / 1e6).toFixed(2)} M comparisons/s).`);
        // The fold and the recurrence scan run side by side on two workers.
        const maxShift = Math.min(Math.max(...state.info.lengths), PERIOD_SETTINGS.shiftsInGrids * layout.grid);
        const [fold, periods] = await Promise.all([
            state.pool.call(0, 'fold', { landmarks: Math.min(layout.n, FOLD_LANDMARKS) }),
            state.pool.call(state.pool.size - 1, 'periods', { ...PERIOD_SETTINGS, maxShift }).catch(() => null),
        ]);
        if (stale()) return;
        Object.assign(state, { fold: fold.coords, periods });
        renderRepeats();
        if (periods) periodMap.setData(layout, periods, state.colormaps[$('colormap').value]);
        selectView(state.view);
    } catch (error) {
        if (!stale()) setStatus(error.message, true);
    } finally {
        if (!stale()) {
            $('run').hidden = false;
            $('stop').hidden = true;
        }
    }
}

/** Abandons the running computation by replacing the worker pool. */
async function stop() {
    state.run++;
    state.pool.terminate();
    state.pool = new Pool(WORKERS);
    $('run').hidden = false;
    $('stop').hidden = true;
    setProgress(0);
    if (await loadSource(state.source, state.label)) setStatus('Stopped.');
}

function showDisplay(bytes) {
    state.display = bytes;
    setContrast(backgroundLevel(bytes), 255);
    heatmap.setBytes(bytes, true);
    refreshScene();
}

// ---------- readout and repeat blocks ----------

function locusText(i, cells = 1) {
    const { name, start } = state.layout.locus(i);
    return `${name}: ${formatBp(start, 5)} to ${formatBp(start + cells * state.layout.grid, 5)}`;
}

function renderReadout(cell) {
    const { layout, assembly, analysis } = state;
    let rows = [['Move over the map', 'to read a pair of loci.']];
    if (cell && layout) {
        const [row, col] = cell;
        const [a, b] = [Math.min(row, col), Math.max(row, col)];
        const reverse = layout.both && row >= col;
        const distance = assembly.matrix[row * layout.n + col];
        const [klass, window] = a === b ? [0, layout.tiers[0][1]] : layout.classify(a, b);
        rows = [['First locus', locusText(a)], ['Second locus', locusText(b)]];
        if (distance === MISSING) {
            rows.push(['Not compared', 'These loci are on different sequences.']);
        } else {
            rows.push(
                ['Strand', a === b ? (reverse ? 'against its own reverse complement' : 'itself') : reverse ? 'reverse complement' : 'same'],
                ['Edit distance', `${distance} over a ${count(window)} bp window`],
                ['Identity', percent(1 - distance / window)],
            );
            if (analysis) rows.push(['Above background', percent(Math.max(0, 1 - distance / analysis.medians[klass]))]);
        }
    }
    renderTerms(rows);
    state.scene?.setMarkers(cell ? [...new Set(cell)] : []);
}

function repeatRecords() {
    const { repeats } = state.periods;
    return Array.from({ length: repeats.length / REPEAT_FIELDS }, (_, k) => {
        const [chrom, start, end, period, copies, identity, loci, tandem] = repeats.subarray(REPEAT_FIELDS * k);
        return { chrom, name: state.layout.names[chrom], start, end, period, copies, identity, loci, tandem: !!tandem };
    });
}

function renderRepeats() {
    const items = (state.periods ? repeatRecords() : []).map((repeat) => {
        const item = document.createElement('li');
        const button = item.appendChild(document.createElement('button'));
        button.type = 'button';
        button.innerHTML = `<b></b><small></small>`;
        button.children[0].textContent = `${repeat.name}: ${formatBp(repeat.start, 5)} to ${formatBp(repeat.end, 5)}`;
        button.children[1].textContent = repeat.tandem
            ? `Tandem array, ${count(repeat.period)} bp unit, ${repeat.copies.toFixed(1)} copies, ${percent(repeat.identity)} identical`
            : `Occurs again ${count(repeat.period)} bp downstream, ${percent(repeat.identity)} identical`;
        button.classList.toggle('pair', !repeat.tandem);
        button.addEventListener('click', () => {
            selectView('periods');
            periodMap.select(repeat);
        });
        return item;
    });
    if (!items.length) {
        const empty = document.createElement('li');
        empty.className = 'note';
        empty.textContent =
            state.periods === undefined
                ? 'Appears a moment after the map is complete.'
                : state.periods
                  ? 'No window recurs downstream within the shifts examined.'
                  : 'The sequences are too short to scan at this window length.';
        items.push(empty);
    }
    $('repeats').replaceChildren(...items);
}

function renderTerms(rows) {
    $('readout').replaceChildren(
        ...rows.flatMap(([term, detail]) => [
            Object.assign(document.createElement('dt'), { textContent: term }),
            Object.assign(document.createElement('dd'), { textContent: detail }),
        ]),
    );
}

function blockRecords() {
    const { blocks } = state.analysis;
    return Array.from({ length: blocks.length / BLOCK_FIELDS }, (_, k) => {
        const [row0, row1, col0, col1, cells, reverse, peakRow, peakCol, , , similarity] = blocks.subarray(BLOCK_FIELDS * k);
        return { rows: [row0, row1], cols: [col0, col1], cells, reverse: !!reverse, peak: [peakRow, peakCol], similarity };
    });
}

function renderBlocks() {
    const records = blockRecords();
    const items = records.map((block) => {
        const item = document.createElement('li');
        const button = item.appendChild(document.createElement('button'));
        button.type = 'button';
        const span = ([from, to]) => locusText(from, to - from + 1);
        button.innerHTML = `<b></b><b></b><small></small>`;
        button.children[0].textContent = span(block.rows);
        button.children[1].textContent = span(block.cols);
        button.children[2].textContent =
            `${block.reverse ? 'Reverse complement' : 'Same strand'}, ${count(block.cells)} cell${block.cells > 1 ? 's' : ''}, ` +
            `up to ${percent(block.similarity)} above background`;
        button.classList.toggle('reverse', block.reverse);
        button.addEventListener('click', () => {
            selectView('map');
            // Reverse-strand blocks are drawn below the diagonal: rows and columns swap.
            const [x, y] = block.reverse ? [block.rows, block.cols] : [block.cols, block.rows];
            heatmap.zoomTo(x[0], x[1], y[0], y[1]);
        });
        return item;
    });
    if (!items.length) {
        const empty = document.createElement('li');
        empty.className = 'note';
        empty.textContent = 'No repeats stand out from the background at this resolution.';
        items.push(empty);
    }
    $('blocks').replaceChildren(...items);
}

// ---------- 3-D views ----------

async function scene() {
    if (!state.scene) {
        const { Scene3D } = await import('./scene3d.js');
        state.scene = new Scene3D($('scene'));
        state.scene.onHover = (i) => {
            if (i === null) return renderReadout(null);
            renderTerms([['Locus', locusText(i)]]);
            state.scene.setMarkers([i]);
        };
    }
    return state.scene;
}

/** Relief of the region shown on the map, max-pooled to at most RELIEF_SIDE². */
async function showRelief() {
    const { layout, display } = state;
    if (!display) return;
    const { x, y, size } = heatmap.view;
    const side = Math.min(RELIEF_SIDE, Math.round(size));
    const [low, high] = heatmap.contrast;
    const lut = state.colormaps[$('colormap').value];
    const levels = new Float32Array(side * side);
    const colors = new Uint8Array(3 * side * side);
    const edge = (origin, k) => Math.min(layout.n - 1, Math.floor(origin + (k * size) / side));
    for (let v = 0; v < side; v++) {
        for (let u = 0; u < side; u++) {
            let peak = 0;
            for (let row = edge(y, v); row <= Math.max(edge(y, v), edge(y, v + 1) - 1); row++) {
                for (let col = edge(x, u); col <= Math.max(edge(x, u), edge(x, u + 1) - 1); col++) {
                    peak = Math.max(peak, display[row * layout.n + col]);
                }
            }
            const level = Math.min(Math.max((peak - low) / Math.max(high - low, 1), 0), 1);
            levels[v * side + u] = level;
            colors.set(lut.subarray(3 * Math.round(level * 255), 3 * Math.round(level * 255) + 3), 3 * (v * side + u));
        }
    }
    (await scene()).showRelief(side, levels, colors);
}

async function showFold() {
    const { layout, fold, analysis } = state;
    if (!fold) return;
    const mode = $('fold-color').value;
    const { gc, repeats, gcMin, gcMax, repeatsMax } = analysis.tracks;
    const lut = state.colormaps[mode === 'repeats' ? 'inferno' : 'viridis'];
    const colors = new Uint8Array(3 * layout.n);
    for (let i = 0; i < layout.n; i++) {
        const chrom = layout.chromOf(i);
        const level = {
            position: (i - layout.offsets[chrom]) / Math.max(1, layout.offsets[chrom + 1] - layout.offsets[chrom] - 1),
            repeats: 0.25 + 0.75 * Math.sqrt(repeats[i] / repeatsMax),
            gc: ((gc[i] || gcMin) - gcMin) / Math.max(gcMax - gcMin, 1e-6),
        }[mode];
        colors.set(lut.subarray(3 * Math.round(level * 255), 3 * Math.round(level * 255) + 3), 3 * i);
    }
    const links = blockRecords().slice(0, LINKED_BLOCKS).map((block) => block.peak);
    (await scene()).showFold(fold, layout.offsets, colors, links);
}

function refreshScene() {
    if (state.view === 'relief') showRelief();
    if (state.view === 'fold') showFold();
}

async function selectView(view) {
    state.view = view;
    for (const tab of document.querySelectorAll('[role=tab]')) tab.setAttribute('aria-selected', tab.dataset.view === view);
    const flat = view === 'map' || view === 'periods';
    $('map').hidden = view !== 'map';
    $('periods').hidden = view !== 'periods';
    $('scene').hidden = flat;
    $('scene').setAttribute('aria-labelledby', `tab-${view}`);
    $('fold-color-label').hidden = view !== 'fold';
    $('caption').textContent =
        view === 'map' && state.layout?.both
            ? `Upper right: same strand. Lower left: reverse complement. ${CAPTIONS.map}`
            : (view === 'fold' && !state.fold) || (view === 'periods' && !state.periods)
              ? 'This view appears a moment after the map is complete.'
              : CAPTIONS[view];
    if (flat) {
        state.scene?.setActive(false);
        heatmap.draw();
    } else {
        (await scene()).setActive(true);
        refreshScene();
    }
}

// ---------- downloads ----------

const exporters = {
    async png() {
        download(`levx-${state.view}.png`, await ({ map: heatmap, periods: periodMap }[state.view] ?? state.scene).toBlob());
    },
    arrow: async () => download('levx-pairs.arrow', [(await state.pool.call(0, 'export', { format: 'arrow' })).bytes]),
    npy: async () => download('levx-matrix.npy', [(await state.pool.call(0, 'export', { format: 'npy' })).bytes]),
    fasta: async () => download('levx-sequence.fa', [(await state.pool.call(0, 'export', { format: 'fasta' })).bytes], 'text/plain'),
    repeats() {
        const lines = ['chrom\tstart\tend\tperiod\tcopies\tidentity\tloci\tkind'];
        for (const r of repeatRecords()) {
            lines.push([r.name, r.start, r.end, r.period, r.copies.toFixed(1), r.identity.toFixed(3), r.loci, r.tandem ? 'tandem' : 'pair'].join('\t'));
        }
        download('levx-repeats.tsv', [lines.join('\n') + '\n'], 'text/tab-separated-values');
    },
    fold() {
        const lines = ['chrom\tstart\tx\ty\tz'];
        for (let i = 0; i < state.layout.n; i++) {
            const { name, start } = state.layout.locus(i);
            lines.push([name, start, ...Array.from(state.fold.subarray(3 * i, 3 * i + 3), (v) => v.toFixed(5))].join('\t'));
        }
        download('levx-fold.tsv', [lines.join('\n') + '\n'], 'text/tab-separated-values');
    },
};

// ---------- wiring ----------

heatmap.onHover = renderReadout;
periodMap.onHover = (cell) => {
    if (!cell) return renderReadout(null);
    renderTerms([
        ['Locus', locusText(cell.locus)],
        ['Shift', `${count(cell.from)} to ${count(cell.to)} bp downstream`],
        ['Best match', cell.identity === null ? 'Past the end of the sequence' : `${percent(cell.identity)} identical over ${count(state.periods.window)} bp`],
    ]);
};

$('pick').addEventListener('click', () => $('file').click());
$('file').addEventListener('change', () => $('file').files[0] && loadFile($('file').files[0]));
async function loadFile(file) {
    await loadSource({ kind: 'fasta', bytes: new Uint8Array(await file.arrayBuffer()) }, file.name);
}
for (const type of ['dragenter', 'dragover', 'dragleave', 'drop']) {
    $('drop').addEventListener(type, (event) => {
        event.preventDefault();
        $('drop').classList.toggle('over', type === 'dragenter' || type === 'dragover');
        if (type === 'drop' && event.dataTransfer.files[0]) loadFile(event.dataTransfer.files[0]);
    });
}
$('url-form').addEventListener('submit', async (event) => {
    event.preventDefault();
    const url = $('url').value;
    setStatus('Fetching…');
    try {
        const response = await fetch(url);
        if (!response.ok) throw new Error(`the server answered ${response.status}`);
        await loadSource({ kind: 'fasta', bytes: new Uint8Array(await response.arrayBuffer()) }, new URL(url).pathname.split('/').pop() || url);
    } catch (error) {
        setStatus(`Could not fetch that URL (${error.message}). The server must allow cross-origin requests; otherwise download the file and choose it here.`, true);
    }
});
$('use-paste').addEventListener('click', () => loadSource({ kind: 'fasta', bytes: new TextEncoder().encode($('paste').value) }, 'Pasted text'));
const synthetic = () => ({ kind: 'synthetic', length: +$('demo-size').value, chromosomes: 2, seed: 1 });
$('demo').addEventListener('click', async () => (await loadSource(synthetic(), 'Synthetic genome')) && run());

$('points').addEventListener('input', () => state.info && suggest());
for (const id of ['grid', 'tiers', 'both', 'trans', 'local']) $(id).addEventListener('input', describePlan);
$('run').addEventListener('click', run);
$('stop').addEventListener('click', stop);

for (const tab of document.querySelectorAll('[role=tab]')) tab.addEventListener('click', () => selectView(tab.dataset.view));
$('colormap').addEventListener('change', () => {
    heatmap.setColormap(state.colormaps[$('colormap').value]);
    if (state.periods) periodMap.setData(state.layout, state.periods, state.colormaps[$('colormap').value]);
    refreshScene();
});
$('scale').addEventListener('change', async () => {
    if (!state.analysis) return;
    showDisplay((await state.pool.call(0, 'display', { corrected: $('scale').value === 'corrected' })).display);
});
for (const id of ['low', 'high']) {
    $(id).addEventListener('input', () => {
        heatmap.setContrast(Math.min(+$('low').value, +$('high').value - 1), +$('high').value);
        refreshScene();
    });
}
$('fold-color').addEventListener('change', showFold);
$('export').addEventListener('click', async (event) => {
    const format = event.target.dataset?.export;
    if (!format) return;
    $('export').open = false;
    const needs = { png: state.layout, arrow: state.analysis, npy: state.analysis, fold: state.fold, repeats: state.periods, fasta: state.info };
    if (!needs[format]) return setStatus('That download is available once the map is complete.', true);
    try {
        await exporters[format]();
    } catch (error) {
        setStatus(error.message, true);
    }
});

(async () => {
    state.colormaps = await state.pool.call(0, 'colormaps');
    $('colormap').replaceChildren(...Object.keys(state.colormaps).map((name) => new Option(name[0].toUpperCase() + name.slice(1), name)));
    heatmap.setColormap(state.colormaps[$('colormap').value]);
    selectView('map');
    if (await loadSource(synthetic(), 'Synthetic genome')) run();
})().catch((error) => setStatus(error.message, true));
