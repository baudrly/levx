// Recurrence map: position across, shift to the next copy up (log scale),
// brighter where a locus's window occurs again at that shift.

import { niceStep } from './heatmap.js';
import { formatBp } from './layout.js';

const MARGIN = { left: 64, top: 14, right: 76, bottom: 40 };
/** Identity shown as the darkest colour; unrelated windows score about this. */
const FLOOR = 0.5;

export class PeriodMap {
    #canvas;
    #style;
    #layout = null;
    #data = null;
    #lut = null;
    #image = null;
    #hover = null;
    #selected = null;
    /** Called with `{ locus, from, to, identity }` under the pointer, or `null`. */
    onHover = () => {};

    constructor(container) {
        this.container = container;
        this.#canvas = container.appendChild(document.createElement('canvas'));
        this.#style = getComputedStyle(container);
        new ResizeObserver(() => this.#draw(true)).observe(container);
        this.#canvas.addEventListener('pointermove', (event) => {
            const bounds = this.#canvas.getBoundingClientRect();
            this.#hover = this.#at(event.clientX - bounds.left, event.clientY - bounds.top);
            this.onHover(this.#hover && this.#describe(this.#hover));
            this.#draw(false);
        });
        this.#canvas.addEventListener('pointerleave', () => {
            this.#hover = null;
            this.onHover(null);
            this.#draw(false);
        });
    }

    /** `data` holds `map`, `edges`, `spectrum` as returned by the scan; `lut` 256 RGB triples. */
    setData(layout, data, lut) {
        this.#layout = layout;
        this.#data = data;
        this.#lut = lut;
        this.#selected = null;
        this.#draw(true);
    }

    /** Outlines a repeat `{ chrom, start, end, period }`, or clears the outline. */
    select(repeat) {
        this.#selected = repeat;
        this.#draw(false);
    }

    get #bins() {
        return this.#data.edges.length - 1;
    }

    #plot() {
        const width = Math.max(1, this.container.clientWidth - MARGIN.left - MARGIN.right);
        const height = Math.max(1, this.container.clientHeight - MARGIN.top - MARGIN.bottom);
        return { left: MARGIN.left, top: MARGIN.top, width, height };
    }

    /** Fractional bin of a shift in bp. */
    #binOf(shift) {
        const { edges } = this.#data;
        let bin = 0;
        while (bin + 1 < this.#bins && edges[bin + 1] <= shift) bin++;
        return bin + Math.min(Math.max((shift - edges[bin]) / (edges[bin + 1] - edges[bin]), 0), 1);
    }

    #at(x, y) {
        if (!this.#data) return null;
        const { left, top, width, height } = this.#plot();
        const [u, v] = [(x - left) / width, (y - top) / height];
        if (u < 0 || v < 0 || u >= 1 || v >= 1) return null;
        return { locus: Math.floor(u * this.#layout.n), bin: Math.floor((1 - v) * this.#bins) };
    }

    #describe({ locus, bin }) {
        const byte = this.#data.map[locus * this.#bins + bin];
        return { locus, from: this.#data.edges[bin], to: this.#data.edges[bin + 1], identity: byte ? (byte - 1) / 254 : null };
    }

    #color(name) {
        return this.#style.getPropertyValue(name).trim();
    }

    /** Renders the map at device resolution, keeping the best identity of the loci under each pixel. */
    #render(width, height) {
        const { map } = this.#data;
        const [n, bins] = [this.#layout.n, this.#bins];
        const missing = parseInt(this.#color('--print-missing').slice(1), 16);
        const image = new ImageData(width, height);
        const column = new Uint8Array(bins);
        for (let x = 0; x < width; x++) {
            const from = Math.floor((x * n) / width);
            const to = Math.max(from + 1, Math.floor(((x + 1) * n) / width));
            column.fill(0);
            for (let locus = from; locus < to; locus++) {
                for (let bin = 0; bin < bins; bin++) column[bin] = Math.max(column[bin], map[locus * bins + bin]);
            }
            for (let y = 0; y < height; y++) {
                const byte = column[Math.floor(((height - 1 - y) * bins) / height)];
                const level = Math.round(Math.min(Math.max(((byte - 1) / 254 - FLOOR) / (1 - FLOOR), 0), 1) * 255);
                const rgb = byte ? this.#lut.subarray(3 * level, 3 * level + 3) : [missing >> 16, (missing >> 8) & 255, missing & 255];
                image.data.set([rgb[0], rgb[1], rgb[2], 255], 4 * (y * width + x));
            }
        }
        return image;
    }

    #draw(rerender) {
        if (!this.#data || !this.container.clientWidth) return;
        const ratio = window.devicePixelRatio || 1;
        const canvas = this.#canvas;
        const [cssWidth, cssHeight] = [this.container.clientWidth, this.container.clientHeight];
        if (canvas.width !== Math.round(cssWidth * ratio) || canvas.height !== Math.round(cssHeight * ratio)) {
            canvas.width = Math.round(cssWidth * ratio);
            canvas.height = Math.round(cssHeight * ratio);
            rerender = true;
        }
        const { left, top, width, height } = this.#plot();
        if (rerender || !this.#image) this.#image = this.#render(Math.round(width * ratio), Math.round(height * ratio));
        const ctx = canvas.getContext('2d');
        ctx.setTransform(1, 0, 0, 1, 0, 0);
        ctx.clearRect(0, 0, canvas.width, canvas.height);
        ctx.putImageData(this.#image, Math.round(left * ratio), Math.round(top * ratio));
        ctx.setTransform(ratio, 0, 0, ratio, 0, 0);

        const layout = this.#layout;
        const { edges, spectrum } = this.#data;
        const toX = (locus) => left + (locus / layout.n) * width;
        const toY = (shift) => top + (1 - this.#binOf(shift) / this.#bins) * height;
        const ink = this.#color('--ink');
        ctx.font = `12px ${this.#style.fontFamily}`;
        ctx.fillStyle = ctx.strokeStyle = ink;
        ctx.lineWidth = 1;

        // Shift axis: 1, 2, 5 × powers of ten.
        ctx.textAlign = 'right';
        ctx.textBaseline = 'middle';
        for (let decade = 10 ** Math.floor(Math.log10(edges[0])); decade <= edges[this.#bins]; decade *= 10) {
            for (const shift of [decade, 2 * decade, 5 * decade]) {
                if (shift < edges[0] || shift > edges[this.#bins]) continue;
                ctx.fillText(formatBp(shift), left - 8, toY(shift));
                ctx.fillRect(left - 4, Math.round(toY(shift)), 4, 1);
            }
        }
        // Position axis, restarting on every sequence.
        ctx.textAlign = 'center';
        ctx.textBaseline = 'top';
        const step = niceStep(layout.n * layout.grid, 6);
        for (let chrom = 0; chrom + 1 < layout.offsets.length; chrom++) {
            const [first, last] = [layout.offsets[chrom], layout.offsets[chrom + 1]];
            for (let bp = 0; bp < (last - first) * layout.grid; bp += step) {
                ctx.fillText(formatBp(bp), toX(first + bp / layout.grid), top + height + 6);
            }
            if (layout.offsets.length > 2 && last > first) {
                ctx.fillText(layout.names[chrom], toX((first + last) / 2), top + height + 22);
            }
            if (chrom > 0) {
                ctx.fillStyle = this.#color('--print-rule');
                ctx.fillRect(Math.round(toX(first)), top, 1, height);
                ctx.fillStyle = ink;
            }
        }
        // Spectrum: share of loci recurring at each shift.
        const peak = Math.max(...spectrum, 1e-9);
        ctx.fillStyle = this.#color('--sun');
        spectrum.forEach((share, bin) => {
            const y = top + (1 - (bin + 1) / this.#bins) * height;
            ctx.fillRect(left + width + 6, y, (share / peak) * (MARGIN.right - 14), Math.max(height / this.#bins, 1));
        });

        ctx.strokeStyle = this.#color('--sun');
        if (this.#selected) {
            const { chrom, start, end, period } = this.#selected;
            const first = layout.offsets[chrom];
            const [x0, x1] = [toX(first + start / layout.grid), toX(first + end / layout.grid)];
            ctx.lineWidth = 1.5;
            ctx.strokeRect(x0 - 3, toY(period) - 7, x1 - x0 + 6, 14);
            ctx.lineWidth = 1;
        }
        if (this.#hover) {
            const x = Math.round(toX(this.#hover.locus + 0.5)) + 0.5;
            const y = Math.round(top + (1 - (this.#hover.bin + 0.5) / this.#bins) * height) + 0.5;
            ctx.globalAlpha = 0.6;
            ctx.beginPath();
            ctx.moveTo(x, top);
            ctx.lineTo(x, top + height);
            ctx.moveTo(left, y);
            ctx.lineTo(left + width + MARGIN.right - 8, y);
            ctx.stroke();
            ctx.globalAlpha = 1;
        }
    }

    /** PNG of the map with its axes. */
    toBlob() {
        return new Promise((resolve) => this.#canvas.toBlob(resolve, 'image/png'));
    }
}
