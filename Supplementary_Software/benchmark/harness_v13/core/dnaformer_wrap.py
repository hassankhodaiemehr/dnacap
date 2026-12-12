"""DNAformer (Bar-Lev et al., Nat. Mach. Intell. 2025) inference on clusters of reads, CPU, published checkpoint.
Returns per-position base probabilities for the 128-nt payload (index of 12 nt removed, as in the original pipeline)."""
import os, sys, numpy as np, torch
EXT = os.environ.get('DNAFORMER_DIR', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ext'))
sys.path.insert(0, os.path.join(EXT, 'Deep-DNA-based-storage'))
import importlib
_model = None; CFG = None; DEV = 'cpu'

def _load():
    global _model, CFG
    if _model is not None: return
    torch.set_num_threads(max(1, int(os.environ.get('DF_THREADS', os.cpu_count()))))
    global DEV
    DEV = 'cuda' if torch.cuda.is_available() else 'cpu'
    from DNN.model_DNAFormer_siamese import net
    class C: pass
    c = C()
    for k, v in dict(index_length=12, label_length=140, corrupt_max_deviation=4, max_number_per_cluster=16, n_head=32,
                     activation='gelu', num_layers=12, d_model=1024, alignment_filters=128, dim_feedforward=2048, output_ch=4,
                     enc_filters=4, p_dropout=0, class_token=0, use_input_scaling=False, filter_index=True, device=DEV).items():
        setattr(c, k, v)
    c.noisy_copies_length = c.label_length + c.corrupt_max_deviation - c.index_length
    CFG = c
    m = net(c)
    ckpt_path = os.path.join(EXT, 'dnaformer_ckpt', 'checkpoints', 'DNAFormer_siamese.pth')
    # Published checkpoint; weights_only=True + numpy dtype tuples breaks on torch 2.5's safe unpickler.
    try:
        from numpy._core import multiarray as _ma
        allow = [_ma.scalar, np.dtype]
        allow += [type(np.dtype(t)) for t in ('float64', 'float32', 'int64', 'int32')]
        with torch.serialization.safe_globals(allow):
            ck = torch.load(ckpt_path, map_location=DEV, weights_only=True)
    except Exception:
        ck = torch.load(ckpt_path, map_location=DEV, weights_only=False)
    m.load_state_dict(ck['model_state_dict'], strict=False); m = m.to(DEV); m.eval(); _model = m

def _onehot(s, L):
    a = np.zeros((4, L), np.float32)
    idx = np.frombuffer(s.encode(), np.uint8); v = np.full(len(idx), -1);
    for c, k in zip(b'ACGT', range(4)): v[idx == c] = k
    n = min(len(v), L); ok = v[:n] >= 0
    a[v[:n][ok], np.arange(n)[ok]] = 1
    return a

def probs(clusters, rng=None, batch=None):
    """clusters: list of lists of full reads (with 12-nt index). Returns (n,128,4) probabilities; clusters with no
    usable read (length within +-4 of 140, as in the original filter) get uniform probabilities."""
    _load(); c = CFG; batch = batch or (256 if DEV == 'cuda' else 32); L = c.noisy_copies_length; P = c.label_length - c.index_length
    rng = rng or np.random.default_rng(0)
    out = np.full((len(clusters), P, 4), 0.25)
    X, XR, idx = [], [], []
    for i, rs in enumerate(clusters):
        rs = [r for r in rs if abs(len(r) - c.label_length) <= c.corrupt_max_deviation]
        if not rs: continue
        if len(rs) > 16: rs = [rs[k] for k in rng.choice(len(rs), 16, replace=False)]
        a = np.zeros((16, 4, L), np.float32); b = np.zeros((16, 4, L), np.float32)
        for k, r in enumerate(rs):
            r = r[c.index_length:]
            oh = _onehot(r, len(r)); a[k, :, :oh.shape[1]] = oh[:, :L]; ohr = oh[:, ::-1]; b[k, :, :ohr.shape[1]] = ohr[:, :L]
        X.append(a); XR.append(b); idx.append(i)
    with torch.inference_mode():
        for s in range(0, len(X), batch):
            xa = torch.from_numpy(np.stack(X[s:s + batch])); xb = torch.from_numpy(np.stack(XR[s:s + batch]))
            pr = torch.softmax(_model(torch.cat([xa, xb], 0).to(DEV))['pred'], dim=1).float().cpu().numpy()    # (B,4,P)
            for k, i in enumerate(idx[s:s + batch]): out[i] = pr[k].T
    return out
