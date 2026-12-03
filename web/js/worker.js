// One worker = one wasm instance holding its own copy of the genome.
import init, { Session, colormap, colormaps, suggest } from '../pkg/levx_wasm.js';

const ready = init();
let session = null;

const transferable = (result) => Object.values(result).filter(ArrayBuffer.isView).map((view) => view.buffer);

const methods = {
    load({ source }) {
        session?.free();
        session =
            source.kind === 'synthetic'
                ? Session.synthetic(source.length, source.chromosomes, source.seed)
                : new Session(source.bytes);
        return { names: session.names(), lengths: Array.from(session.lengths()), features: JSON.parse(session.features()) };
    },
    suggest: ({ total, target }) => ({ params: Array.from(suggest(total, target)) }),
    colormaps: () => Object.fromEntries(colormaps().map((name) => [name, colormap(name)])),
    configure({ grid, tiers, both, trans, local }) {
        session.configure(grid, Float64Array.from(tiers.flat()), both, trans, local);
        return { n: session.n(), offsets: session.offsets() };
    },
    rows: ({ from, to }) => ({ rows: session.rows(from, to) }),
    analyse({ matrix, corrected }) {
        session.load(matrix);
        return {
            display: session.display(corrected),
            medians: session.medians(),
            decay: session.decay(),
            tracks: session.tracks(),
            blocks: session.blocks(40),
        };
    },
    display: ({ corrected }) => ({ display: session.display(corrected) }),
    fold: ({ landmarks }) => ({ coords: session.fold(landmarks) }),
    periods({ maxShift, minIdentity, bins }) {
        const window = session.scan_periods(maxShift, minIdentity, bins);
        return {
            window,
            map: session.period_map(),
            edges: session.period_edges(),
            spectrum: session.period_spectrum(),
            repeats: session.period_repeats(),
        };
    },
    export: ({ format }) => ({ bytes: session[format]() }),
};

self.onmessage = async ({ data: { id, method, args } }) => {
    try {
        await ready;
        const result = methods[method](args);
        self.postMessage({ id, result }, transferable(result));
    } catch (error) {
        self.postMessage({ id, error: String(error?.message ?? error) });
    }
};
