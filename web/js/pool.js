// Pool of wasm workers with promise-based calls.

export class Pool {
    #workers;
    #pending = new Map();
    #nextId = 0;

    constructor(size) {
        this.#workers = Array.from({ length: size }, () => {
            const worker = new Worker(new URL('./worker.js', import.meta.url), { type: 'module' });
            worker.onmessage = ({ data: { id, result, error } }) => {
                const { resolve, reject } = this.#pending.get(id);
                this.#pending.delete(id);
                error === undefined ? resolve(result) : reject(new Error(error));
            };
            worker.onerror = (event) => this.#fail(new Error(event.message || 'worker failed to start'));
            return worker;
        });
    }

    get size() {
        return this.#workers.length;
    }

    /** Runs `method` on worker `index`. */
    call(index, method, args = {}, transfer = []) {
        return new Promise((resolve, reject) => {
            const id = this.#nextId++;
            this.#pending.set(id, { resolve, reject });
            this.#workers[index].postMessage({ id, method, args }, transfer);
        });
    }

    /** Runs `method` on every worker; resolves with the first worker's result. */
    async all(method, args = {}) {
        const results = await Promise.all(this.#workers.map((_, index) => this.call(index, method, args)));
        return results[0];
    }

    /** Stops every worker; calls still in flight reject. */
    terminate() {
        this.#workers.forEach((worker) => worker.terminate());
        this.#fail(new Error('stopped'));
    }

    #fail(error) {
        this.#pending.forEach(({ reject }) => reject(error));
        this.#pending.clear();
    }
}

/**
 * Computes every row on the pool, handing chunks of rows to `onChunk(from, to, rows)`
 * as they arrive. Chunks hold similar numbers of cells so workers stay evenly loaded.
 */
export async function computeRows(pool, n, onChunk) {
    const target = Math.max(n, Math.ceil((n * (n - 1)) / 2 / (pool.size * 24)));
    const chunks = [];
    for (let from = 0, cells = 0, i = 0; i < n; i++) {
        cells += n - i - 1;
        if (cells >= target || i === n - 1) {
            chunks.push([from, i + 1]);
            from = i + 1;
            cells = 0;
        }
    }
    let next = 0;
    const drain = async (index) => {
        while (next < chunks.length) {
            const [from, to] = chunks[next++];
            onChunk(from, to, (await pool.call(index, 'rows', { from, to })).rows);
        }
    };
    await Promise.all(Array.from({ length: pool.size }, (_, index) => drain(index)));
}
