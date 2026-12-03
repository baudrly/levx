// WebGL2 map of the display bytes with pan/zoom, axes, tracks and a crosshair.

import { formatBp } from './layout.js';

const MARGIN = { left: 64, top: 58, right: 10, bottom: 10 };
const TRACK_HEIGHT = 9;
const MAX_ZOOM_CELLS = 8;

const VERTEX = `#version 300 es
in vec2 corner;
out vec2 uv;
void main() {
    uv = vec2(corner.x, 1.0 - corner.y);
    gl_Position = vec4(corner * 2.0 - 1.0, 0.0, 1.0);
}`;

const FRAGMENT = `#version 300 es
precision highp float;
uniform sampler2D cells;
uniform sampler2D palette;
uniform vec4 view;      // x0, y0, width, height in cells
uniform float count;
uniform vec2 contrast;  // low and high display byte
uniform vec3 missing;
uniform vec3 outside;
in vec2 uv;
out vec4 color;
void main() {
    vec2 cell = view.xy + uv * view.zw;
    if (cell.x < 0.0 || cell.y < 0.0 || cell.x >= count || cell.y >= count) {
        color = vec4(outside, 1.0);
        return;
    }
    float byte = texture(cells, cell / count).r * 255.0;
    float level = clamp((byte - contrast.x) / max(contrast.y - contrast.x, 1.0), 0.0, 1.0);
    color = vec4(byte < 0.5 ? missing : texture(palette, vec2(level, 0.5)).rgb, 1.0);
}`;

/** Next mip level of a square byte image, keeping the brightest cell of each 2×2 block. */
function maxPool(source, size) {
    const half = Math.max(1, size >> 1);
    const pooled = new Uint8Array(half * half);
    for (let y = 0; y < half; y++) {
        const y0 = Math.min(2 * y, size - 1) * size;
        const y1 = Math.min(2 * y + 1, size - 1) * size;
        for (let x = 0; x < half; x++) {
            const x0 = Math.min(2 * x, size - 1);
            const x1 = Math.min(2 * x + 1, size - 1);
            pooled[y * half + x] = Math.max(source[y0 + x0], source[y0 + x1], source[y1 + x0], source[y1 + x1]);
        }
    }
    return pooled;
}

/** Smallest of 1, 2, 5 × 10^k that divides `span` into at most `ticks` steps. */
export function niceStep(span, ticks) {
    const raw = span / ticks;
    const magnitude = 10 ** Math.floor(Math.log10(raw));
    return [1, 2, 5, 10].map((k) => k * magnitude).find((step) => step >= raw);
}

export class Heatmap {
    #gl;
    #program;
    #uniforms = {};
    #cells;
    #palette;
    #overlay;
    #plot;
    #frame = 0;
    #layout = null;
    #tracks = null;
    #hover = null;
    #style;
    view = { x: 0, y: 0, size: 1 };
    contrast = [1, 255];
    /** Called with `(row, col)` under the pointer, or `null`. */
    onHover = () => {};
    /** Called whenever the visible region changes. */
    onView = () => {};

    constructor(container) {
        this.container = container;
        this.#plot = container.appendChild(document.createElement('canvas'));
        this.#overlay = container.appendChild(document.createElement('canvas'));
        this.#plot.className = 'map-cells';
        this.#overlay.className = 'map-overlay';
        this.#style = getComputedStyle(container);

        const gl = (this.#gl = this.#plot.getContext('webgl2', { antialias: false, preserveDrawingBuffer: true }));
        if (!gl) throw new Error('WebGL2 is not available in this browser');
        const program = (this.#program = gl.createProgram());
        for (const [type, source] of [[gl.VERTEX_SHADER, VERTEX], [gl.FRAGMENT_SHADER, FRAGMENT]]) {
            const shader = gl.createShader(type);
            gl.shaderSource(shader, source);
            gl.compileShader(shader);
            if (!gl.getShaderParameter(shader, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(shader));
            gl.attachShader(program, shader);
        }
        gl.linkProgram(program);
        gl.useProgram(program);
        for (const name of ['cells', 'palette', 'view', 'count', 'contrast', 'missing', 'outside']) {
            this.#uniforms[name] = gl.getUniformLocation(program, name);
        }
        gl.bindBuffer(gl.ARRAY_BUFFER, gl.createBuffer());
        gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([0, 0, 1, 0, 0, 1, 1, 1]), gl.STATIC_DRAW);
        gl.enableVertexAttribArray(0);
        gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0);
        gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1);
        this.#cells = this.#texture(0);
        this.#palette = this.#texture(1);
        gl.uniform1i(this.#uniforms.cells, 0);
        gl.uniform1i(this.#uniforms.palette, 1);
        this.maxSize = gl.getParameter(gl.MAX_TEXTURE_SIZE);

        new ResizeObserver(() => this.draw()).observe(container);
        this.#bindPointer();
    }

    #texture(unit) {
        const gl = this.#gl;
        const texture = gl.createTexture();
        gl.activeTexture(gl.TEXTURE0 + unit);
        gl.bindTexture(gl.TEXTURE_2D, texture);
        for (const [name, value] of [
            [gl.TEXTURE_MIN_FILTER, unit ? gl.LINEAR : gl.NEAREST],
            [gl.TEXTURE_MAG_FILTER, unit ? gl.LINEAR : gl.NEAREST],
            [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE],
            [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE],
        ]) {
            gl.texParameteri(gl.TEXTURE_2D, name, value);
        }
        return texture;
    }

    /** Sets the grid layout and resets the view to the whole matrix. */
    setLayout(layout) {
        this.#layout = layout;
        this.#tracks = null;
        this.#hover = null;
        this.view = { x: 0, y: 0, size: layout.n };
        this.onView(this.view);
    }

    /** Per-locus tracks: `{ gc, repeats }` as Float32Arrays. */
    setTracks(tracks) {
        this.#tracks = tracks;
        this.draw();
    }

    /**
     * Uploads display bytes. With `final`, max-pooled mip levels are added so thin
     * diagonals survive zooming out; provisional uploads skip them for speed.
     */
    setBytes(bytes, final) {
        const gl = this.#gl;
        const n = this.#layout.n;
        gl.activeTexture(gl.TEXTURE0);
        let level = 0;
        for (let size = n, image = bytes; ; level++) {
            gl.texImage2D(gl.TEXTURE_2D, level, gl.R8, size, size, 0, gl.RED, gl.UNSIGNED_BYTE, image);
            if (!final || size === 1) break;
            image = maxPool(image, size);
            size = Math.max(1, size >> 1);
        }
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAX_LEVEL, level);
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, final ? gl.NEAREST_MIPMAP_NEAREST : gl.NEAREST);
        this.draw();
    }

    /** `lut` holds 256 RGB triples. */
    setColormap(lut) {
        const gl = this.#gl;
        gl.activeTexture(gl.TEXTURE1);
        gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGB8, 256, 1, 0, gl.RGB, gl.UNSIGNED_BYTE, lut);
        this.draw();
    }

    setContrast(low, high) {
        this.contrast = [low, high];
        this.draw();
    }

    /** Shows cells `[x0, x1] × [y0, y1]` with some margin, keeping the view square. */
    zoomTo(x0, x1, y0, y1) {
        const size = Math.max(x1 - x0, y1 - y0, MAX_ZOOM_CELLS) * 1.6 + 2;
        this.#setView((x0 + x1 + 1 - size) / 2, (y0 + y1 + 1 - size) / 2, size);
    }

    reset() {
        this.#setView(0, 0, this.#layout.n);
    }

    #setView(x, y, size) {
        const n = this.#layout.n;
        size = Math.min(Math.max(size, MAX_ZOOM_CELLS), n);
        this.view = { x: Math.min(Math.max(x, 0), n - size), y: Math.min(Math.max(y, 0), n - size), size };
        this.onView(this.view);
        this.draw();
    }

    #rect() {
        const width = this.container.clientWidth - MARGIN.left - MARGIN.right;
        const height = this.container.clientHeight - MARGIN.top - MARGIN.bottom;
        const side = Math.max(1, Math.floor(Math.min(width, height)));
        return { left: MARGIN.left + Math.floor((width - side) / 2), top: MARGIN.top, side };
    }

    #cellAt(event) {
        const bounds = this.container.getBoundingClientRect();
        const { left, top, side } = this.#rect();
        const u = (event.clientX - bounds.left - left) / side;
        const v = (event.clientY - bounds.top - top) / side;
        return { u, v, col: this.view.x + u * this.view.size, row: this.view.y + v * this.view.size };
    }

    #bindPointer() {
        const target = this.#overlay;
        let drag = null;
        target.addEventListener('wheel', (event) => {
            if (!this.#layout) return;
            event.preventDefault();
            const { u, v, col, row } = this.#cellAt(event);
            const size = this.view.size * Math.exp(event.deltaY * 0.0015);
            const clamped = Math.min(Math.max(size, MAX_ZOOM_CELLS), this.#layout.n);
            this.#setView(col - u * clamped, row - v * clamped, clamped);
        }, { passive: false });
        target.addEventListener('pointerdown', (event) => {
            if (!this.#layout) return;
            target.setPointerCapture(event.pointerId);
            drag = { x: event.clientX, y: event.clientY, view: { ...this.view } };
        });
        target.addEventListener('pointermove', (event) => {
            if (!this.#layout) return;
            if (drag) {
                const scale = drag.view.size / this.#rect().side;
                this.#setView(drag.view.x - (event.clientX - drag.x) * scale, drag.view.y - (event.clientY - drag.y) * scale, drag.view.size);
            }
            const { col, row } = this.#cellAt(event);
            const n = this.#layout.n;
            const inside = col >= 0 && row >= 0 && col < n && row < n;
            this.setHover(inside ? [Math.floor(row), Math.floor(col)] : null);
        });
        target.addEventListener('pointerup', () => (drag = null));
        target.addEventListener('pointerleave', () => this.setHover(null));
        target.addEventListener('dblclick', () => this.#layout && this.reset());
    }

    /** Moves the crosshair to `[row, col]` (or hides it) and notifies `onHover`. */
    setHover(cell) {
        if (cell?.[0] === this.#hover?.[0] && cell?.[1] === this.#hover?.[1]) return;
        this.#hover = cell;
        this.onHover(cell);
        this.draw();
    }

    draw() {
        cancelAnimationFrame(this.#frame);
        this.#frame = requestAnimationFrame(() => this.#render());
    }

    #color(name) {
        return this.#style.getPropertyValue(name).trim();
    }

    #rgb(name) {
        const hex = parseInt(this.#color(name).slice(1), 16);
        return [(hex >> 16) / 255, ((hex >> 8) & 255) / 255, (hex & 255) / 255];
    }

    #render() {
        if (!this.#layout) return;
        const gl = this.#gl;
        const ratio = window.devicePixelRatio || 1;
        const { left, top, side } = this.#rect();
        Object.assign(this.#plot.style, { left: `${left}px`, top: `${top}px`, width: `${side}px`, height: `${side}px` });
        const pixels = Math.round(side * ratio);
        if (this.#plot.width !== pixels) this.#plot.width = this.#plot.height = pixels;
        gl.viewport(0, 0, pixels, pixels);
        gl.uniform4f(this.#uniforms.view, this.view.x, this.view.y, this.view.size, this.view.size);
        gl.uniform1f(this.#uniforms.count, this.#layout.n);
        gl.uniform2f(this.#uniforms.contrast, ...this.contrast);
        gl.uniform3f(this.#uniforms.missing, ...this.#rgb('--print-missing'));
        gl.uniform3f(this.#uniforms.outside, ...this.#rgb('--paper'));
        gl.drawArrays(gl.TRIANGLE_STRIP, 0, 4);
        this.#renderOverlay(left, top, side, ratio);
    }

    #renderOverlay(left, top, side, ratio) {
        const canvas = this.#overlay;
        const width = this.container.clientWidth;
        const height = this.container.clientHeight;
        if (canvas.width !== Math.round(width * ratio) || canvas.height !== Math.round(height * ratio)) {
            canvas.width = Math.round(width * ratio);
            canvas.height = Math.round(height * ratio);
        }
        const ctx = canvas.getContext('2d');
        ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
        ctx.clearRect(0, 0, width, height);
        const layout = this.#layout;
        const { x, y, size } = this.view;
        const scale = side / size;
        const toX = (cell) => left + (cell - x) * scale;
        const toY = (cell) => top + (cell - y) * scale;
        const ink = this.#color('--ink');
        const soft = this.#color('--ink-soft');
        ctx.font = `12px ${this.#style.fontFamily}`;
        ctx.lineWidth = 1;

        // Tracks above the map: one coloured tick per screen column.
        if (this.#tracks) {
            const rows = [
                ['repeats', this.#tracks.repeats, this.#rgb('--sun'), (v) => Math.sqrt(v / this.#tracks.repeatsMax)],
                ['GC', this.#tracks.gc, this.#rgb('--blue'), (v) => (v - this.#tracks.gcMin) / (this.#tracks.gcMax - this.#tracks.gcMin)],
            ];
            rows.forEach(([label, values, [r, g, b], level], k) => {
                const y0 = top - 6 - (rows.length - k) * (TRACK_HEIGHT + 3);
                ctx.fillStyle = soft;
                ctx.textAlign = 'right';
                ctx.textBaseline = 'middle';
                ctx.fillText(label, left - 8, y0 + TRACK_HEIGHT / 2);
                for (let px = 0; px < side; px++) {
                    const from = Math.floor(x + px / scale);
                    const to = Math.max(from + 1, Math.ceil(x + (px + 1) / scale));
                    let peak = NaN;
                    for (let i = from; i < to && i < layout.n; i++) peak = peak > values[i] ? peak : values[i];
                    if (Number.isNaN(peak)) continue;
                    ctx.fillStyle = `rgba(${r * 255}, ${g * 255}, ${b * 255}, ${0.08 + 0.92 * Math.min(Math.max(level(peak), 0), 1)})`;
                    ctx.fillRect(left + px, y0, 1, TRACK_HEIGHT);
                }
            });
        }

        // Position ticks on the top and left edges, restarting on every sequence.
        ctx.strokeStyle = ink;
        ctx.fillStyle = ink;
        const step = niceStep(size * layout.grid, 5);
        for (let chrom = 0; chrom + 1 < layout.offsets.length; chrom++) {
            const first = layout.offsets[chrom];
            const last = layout.offsets[chrom + 1];
            if (last <= x || first >= x + size) continue;
            const fromBp = Math.max(0, Math.ceil(((x - first) * layout.grid) / step)) * step;
            for (let bp = fromBp; bp < (last - first) * layout.grid && first + bp / layout.grid <= x + size; bp += step) {
                const cell = first + bp / layout.grid;
                const label = formatBp(bp);
                ctx.textAlign = 'center';
                ctx.textBaseline = 'bottom';
                ctx.fillText(label, toX(cell), top - 34);
                ctx.textAlign = 'right';
                ctx.textBaseline = 'middle';
                ctx.fillText(label, left - 8, toY(cell));
                ctx.beginPath();
                ctx.moveTo(left - 4, toY(cell) + 0.5);
                ctx.lineTo(left, toY(cell) + 0.5);
                ctx.stroke();
            }
        }

        ctx.save();
        ctx.beginPath();
        ctx.rect(left, top, side, side);
        ctx.clip();
        // Sequence boundaries and names.
        ctx.strokeStyle = this.#color('--print-rule');
        ctx.fillStyle = this.#color('--print-text');
        ctx.textAlign = 'left';
        ctx.textBaseline = 'top';
        for (let chrom = 0; chrom + 1 < layout.offsets.length; chrom++) {
            const first = layout.offsets[chrom];
            if (chrom > 0) {
                ctx.beginPath();
                ctx.moveTo(toX(first) + 0.5, top);
                ctx.lineTo(toX(first) + 0.5, top + side);
                ctx.moveTo(left, toY(first) + 0.5);
                ctx.lineTo(left + side, toY(first) + 0.5);
                ctx.stroke();
            }
            if (layout.offsets.length > 2 && layout.offsets[chrom + 1] > first) {
                ctx.fillText(layout.names[chrom], Math.max(toX(first), left) + 6, Math.max(toY(first), top) + 6);
            }
        }
        if (this.#hover) {
            const [row, col] = this.#hover;
            ctx.strokeStyle = this.#color('--sun');
            ctx.strokeRect(toX(col) - 0.5, toY(row) - 0.5, Math.max(scale, 2) + 1, Math.max(scale, 2) + 1);
            ctx.globalAlpha = 0.45;
            ctx.beginPath();
            ctx.moveTo(toX(col + 0.5), top);
            ctx.lineTo(toX(col + 0.5), top + side);
            ctx.moveTo(left, toY(row + 0.5));
            ctx.lineTo(left + side, toY(row + 0.5));
            ctx.stroke();
        }
        ctx.restore();
    }

    /** PNG of the cells currently shown. */
    toBlob() {
        this.#render();
        return new Promise((resolve) => this.#plot.toBlob(resolve, 'image/png'));
    }
}
