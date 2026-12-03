// Grid layout shared by the map, the readout and the row assembler.
// Mirrors the tier logic of levx-core's engine.

export const MISSING = 0xffff;

export class Layout {
    /**
     * @param {{grid: number, tiers: number[][], both: boolean, trans: boolean, local: boolean}} params
     *        tiers are `[maxSeparation, window]` pairs.
     * @param {Uint32Array} offsets first grid point of every sequence, then the total.
     * @param {string[]} names
     */
    constructor(params, offsets, names) {
        Object.assign(this, params, { offsets, names, n: offsets[offsets.length - 1] });
        this.steps = this.tiers.slice(0, -1).map(([separation]) => Math.floor(separation / this.grid));
        this.transWindow = this.tiers[this.tiers.length - 1][1];
    }

    /** Number of locus pairs that are compared, per strand. */
    get pairs() {
        const triangle = (points) => (points * (points - 1)) / 2;
        if (this.trans) return triangle(this.n);
        return Array.from(this.offsets.subarray(1), (end, chrom) => triangle(end - this.offsets[chrom])).reduce((a, b) => a + b, 0);
    }

    chromOf(i) {
        let chrom = 0;
        while (this.offsets[chrom + 1] <= i) chrom++;
        return chrom;
    }

    /** `[class, window]` of the pair of grid points (a, b); class `tiers.length` is inter-sequence. */
    classify(a, b) {
        if (this.chromOf(a) !== this.chromOf(b)) return [this.tiers.length, this.transWindow];
        const tier = this.steps.findIndex((step) => Math.abs(a - b) <= step);
        const klass = tier < 0 ? this.tiers.length - 1 : tier;
        return [klass, this.tiers[klass][1]];
    }

    /** Runs `[from, to, window]` of columns right of the diagonal in row `i`. */
    segments(i) {
        const end = this.offsets[this.chromOf(i) + 1];
        const runs = [];
        let from = i + 1;
        this.tiers.forEach(([, window], tier) => {
            const to = tier < this.steps.length ? Math.min(end, i + this.steps[tier] + 1) : end;
            if (to > from) {
                runs.push([from, to, window]);
                from = to;
            }
        });
        if (this.trans && end < this.n) runs.push([end, this.n, this.transWindow]);
        return runs;
    }

    /** Sequence name and start (bp) of grid point `i`. */
    locus(i) {
        const chrom = this.chromOf(i);
        return { chrom, name: this.names[chrom], start: (i - this.offsets[chrom]) * this.grid };
    }
}

/** Formats a base-pair quantity with an adaptive unit. */
export function formatBp(bp, digits = 3) {
    const [scale, unit] = bp >= 1e9 ? [1e9, 'Gb'] : bp >= 1e6 ? [1e6, 'Mb'] : bp >= 1e3 ? [1e3, 'kb'] : [1, 'bp'];
    return `${Number((bp / scale).toPrecision(digits))} ${unit}`;
}

/**
 * Dense matrix assembled from worker rows, with a provisional raw-identity
 * byte image so the map can be drawn while rows are still arriving.
 */
export class Assembly {
    #luts = new Map();

    constructor(layout) {
        this.layout = layout;
        this.matrix = new Uint16Array(layout.n * layout.n);
        this.bytes = new Uint8Array(layout.n * layout.n);
    }

    /** Display byte of distance `d` over `window`: 0 = missing, 1–255 = identity. */
    #lut(window) {
        let lut = this.#luts.get(window);
        if (!lut) {
            lut = Uint8Array.from({ length: window + 1 }, (_, d) => 1 + Math.round((1 - d / window) * 254));
            this.#luts.set(window, lut);
        }
        return lut;
    }

    /** Stores rows `from..to` as packed by `Session.rows`. */
    scatter(from, to, rows) {
        const { n, both, tiers } = this.layout;
        const { matrix, bytes } = this;
        let at = 0;
        for (let i = from; i < to; i++) {
            const forward = at;
            const reverse = both ? forward + (n - i - 1) : forward - 1;
            matrix.set(rows.subarray(forward, forward + n - i - 1), i * n + i + 1);
            for (let j = i + 1; j < n; j++) matrix[j * n + i] = rows[reverse + j - i];
            matrix[i * n + i] = both ? rows[reverse] : 0;
            bytes[i * n + i] = both ? this.#lut(tiers[0][1])[rows[reverse]] : 255;
            let computed = i + 1;
            for (const [start, end, window] of this.layout.segments(i)) {
                const lut = this.#lut(window);
                for (let j = start; j < end; j++) {
                    bytes[i * n + j] = lut[rows[forward + j - i - 1]];
                    bytes[j * n + i] = lut[rows[reverse + j - i]];
                }
                computed = end;
            }
            bytes.fill(0, i * n + computed, (i + 1) * n);
            for (let j = computed; j < n; j++) bytes[j * n + i] = 0;
            at += (both ? 2 : 1) * (n - i) - 1;
        }
    }
}
