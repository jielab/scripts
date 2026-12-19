"""Bounded fork workers decode PGEN into shared RAM, without array IPC copies."""
import multiprocessing as mp
import numpy as np

_state = None
_readers = {}


def _decode(task):
    slot, chromosome, indices = task
    sources, factory, buffers, chunk, samples = _state
    source = sources[chromosome]
    if chromosome not in _readers:
        manager = factory(source, source['subset'])
        _readers[chromosome] = (manager, manager.__enter__())
    reader = _readers[chromosome][1]
    order = np.argsort(indices)
    values = np.empty((len(indices), samples), dtype=np.float32)
    reader.read_dosages_list(np.ascontiguousarray(indices[order]), values, allele_idx=1)
    values = np.ascontiguousarray(values[np.argsort(order)][:, source['reorder']])
    missing = (values == -9) | ~np.isfinite(values)
    if np.any((~missing) & ((values < 0) | (values > 2))):
        raise ValueError(f'chr{chromosome}: unrecognized dosage outside [0, 2]')
    values[missing] = -1
    dest = np.frombuffer(buffers[slot], dtype=np.float32).reshape(chunk, samples)
    dest[:len(values)] = values
    return len(values)


def blocks(variants, sources, chunk, factory, workers):
    global _state, _readers
    context = mp.get_context('fork')
    samples = len(next(iter(sources.values()))['subset'])
    buffers = [context.RawArray('f', chunk * samples) for _ in range(workers)]
    _state = sources, factory, buffers, chunk, samples
    _readers = {}
    print(f'PRSformer decode: {workers} processes, {chunk} SNPs per worker, bounded shared RAM', flush=True)
    def chunks():
        for chromosome, rows in variants.groupby('CHR', sort=True):
            for start in range(0, len(rows), chunk):
                yield int(chromosome), rows.iloc[start:start + chunk]
    iterator = iter(chunks())
    try:
        with context.Pool(workers) as pool:
            while True:
                batch = []
                for _ in range(workers):
                    item = next(iterator, None)
                    if item is None:
                        break
                    batch.append(item)
                if not batch:
                    break
                tasks = [(slot, chrom, rows.source_index.to_numpy(dtype=np.uint32))
                         for slot, (chrom, rows) in enumerate(batch)]
                lengths = pool.map(_decode, tasks)
                # Slots are not reused until the consumer has consumed the whole batch.
                for slot, ((_, rows), length) in enumerate(zip(batch, lengths)):
                    values = np.frombuffer(buffers[slot], dtype=np.float32).reshape(chunk, samples)
                    yield rows, values[:length]
    finally:
        _state = None
