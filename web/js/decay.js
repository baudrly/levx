// Line chart of mean identity against genomic separation (log scale).

import { formatBp } from './layout.js';

const SVG = 'http://www.w3.org/2000/svg';
const SIZE = { width: 300, height: 170, left: 38, right: 12, top: 10, bottom: 26 };

function el(name, attributes = {}, text) {
    const node = document.createElementNS(SVG, name);
    for (const [key, value] of Object.entries(attributes)) node.setAttribute(key, value);
    if (text !== undefined) node.textContent = text;
    return node;
}

/**
 * Renders into `container`. `bins` are `[separationBp, forward, reverse]` rows
 * (reverse is NaN when only one strand was compared); `tiers` are
 * `[maxSeparation, window]` pairs marking where the window length changes.
 */
export function renderDecay(container, bins, tiers) {
    const both = bins.some(([, , reverse]) => !Number.isNaN(reverse));
    const series = [
        { name: 'forward', key: 1, color: 'var(--blue)' },
        ...(both ? [{ name: 'reverse complement', key: 2, color: 'var(--rose)' }] : []),
    ];
    const values = bins.flatMap((bin) => series.map((s) => bin[s.key]));
    const [low, high] = [Math.min(...values), Math.max(...values)];
    const pad = Math.max((high - low) * 0.12, 0.01);
    const [yMin, yMax] = [Math.max(0, low - pad), Math.min(1, high + pad)];
    const [xMin, xMax] = [Math.log10(bins[0][0]), Math.log10(bins[bins.length - 1][0])];
    const { width, height, left, right, top, bottom } = SIZE;
    const toX = (bp) => left + ((Math.log10(bp) - xMin) / Math.max(xMax - xMin, 1e-9)) * (width - left - right);
    const toY = (v) => top + (1 - (v - yMin) / (yMax - yMin)) * (height - top - bottom);

    const svg = el('svg', { viewBox: `0 0 ${width} ${height}`, role: 'img', 'aria-label': 'Mean identity by separation' });
    for (let k = 0; k <= 2; k++) {
        const v = yMin + (k / 2) * (yMax - yMin);
        svg.append(
            el('line', { x1: left, x2: width - right, y1: toY(v), y2: toY(v), class: 'grid' }),
            el('text', { x: left - 6, y: toY(v), class: 'tick', 'text-anchor': 'end', 'dominant-baseline': 'middle' }, `${Math.round(v * 100)}%`),
        );
    }
    for (let decade = Math.ceil(xMin); decade <= Math.floor(xMax); decade++) {
        svg.append(el('text', { x: toX(10 ** decade), y: height - 8, class: 'tick', 'text-anchor': 'middle' }, formatBp(10 ** decade)));
    }
    for (const [separation] of tiers.slice(0, -1)) {
        if (Math.log10(separation) > xMin && Math.log10(separation) < xMax) {
            svg.append(el('line', { x1: toX(separation), x2: toX(separation), y1: top, y2: height - bottom, class: 'tier' }));
        }
    }
    for (const { key, color } of series) {
        const points = bins.map((bin) => `${toX(bin[0]).toFixed(1)},${toY(bin[key]).toFixed(1)}`).join(' ');
        svg.append(el('polyline', { points, class: 'series', stroke: color }));
    }
    const cursor = svg.appendChild(el('line', { y1: top, y2: height - bottom, class: 'cursor', visibility: 'hidden' }));
    const dots = series.map(({ color }) => svg.appendChild(el('circle', { r: 4, fill: color, class: 'dot', visibility: 'hidden' })));

    const legend = document.createElement('p');
    legend.className = 'legend';
    legend.replaceChildren(
        ...series.map(({ name, color }) => {
            const item = document.createElement('span');
            item.innerHTML = `<i style="background:${color}"></i>${name}`;
            return item;
        }),
    );
    const tip = document.createElement('p');
    tip.className = 'tip';
    tip.textContent = 'Dashed lines mark where the window length changes.';
    const percent = (v) => `${(v * 100).toFixed(1)}%`;
    svg.addEventListener('pointermove', (event) => {
        const bounds = svg.getBoundingClientRect();
        const x = ((event.clientX - bounds.left) / bounds.width) * width;
        const bin = bins.reduce((best, candidate) => (Math.abs(toX(candidate[0]) - x) < Math.abs(toX(best[0]) - x) ? candidate : best));
        cursor.setAttribute('x1', toX(bin[0]));
        cursor.setAttribute('x2', toX(bin[0]));
        cursor.setAttribute('visibility', 'visible');
        dots.forEach((dot, k) => {
            dot.setAttribute('cx', toX(bin[0]));
            dot.setAttribute('cy', toY(bin[series[k].key]));
            dot.setAttribute('visibility', 'visible');
        });
        tip.textContent = `${formatBp(bin[0])} apart: ${series.map((s) => `${percent(bin[s.key])} ${s.name}`).join(', ')}`;
    });

    const table = document.createElement('details');
    table.innerHTML = `<summary>Show values</summary><table><thead><tr><th>Separation</th>${series.map((s) => `<th>${s.name}</th>`).join('')}</tr></thead><tbody>${bins
        .map((bin) => `<tr><td>${formatBp(bin[0])}</td>${series.map((s) => `<td>${percent(bin[s.key])}</td>`).join('')}</tr>`)
        .join('')}</tbody></table>`;
    container.replaceChildren(...(both ? [legend] : []), svg, tip, table);
}
