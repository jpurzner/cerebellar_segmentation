"""
Layer segmentation network trained on the combined corpus (2026-11-27; the user, after the crude shape model:
"this doesn't seem useable, are there alternative approaches you can attempt").

A U-Net learns shape and stain appearance together from 191 Allen P7 Nissl sections and 19 IF sections
(seg_data.py), with damage added in training (bleached patches, missing NeuN / p27, noise, blur, contrast, tears)
so it holds up on worse sections.

    python3 scripts/seg_unet.py train <fold> [iters] [--no-allen]    # IF animals of <fold> held out
    python3 scripts/seg_unet.py eval <fold>                         # held-out IF sections, clean and damaged
    python3 scripts/seg_unet.py predict <ckpt> <id ...>              # label maps

Folds (IF animals held out; Allen offsets in the same 1 mm block also held out):
  0: 2018-2 (s1_2 s2_2 s3_2), 2017-C (s4_C s5_C s6_C)      Allen -2000..-1000
  1: 2018-4 (s1_4 s2_4), 2017-A (s4_A s5_A), 2017-B (s5_B) Allen -1000..0
  2: 2018-5 (s1_5 s2_5 s3_5), 2017-F (s4_F s5_F)           Allen 0..1000
  3: 2017-G (s5_G s6_G), 2017-E (s5_E)                      Allen 1000..2000
Classes: 0 background, 1 EGL, 2 ML, 3 IGL, 4 white matter; 255 not scored.
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as Fnn

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "outputs/seg/data"
OUT = ROOT / "outputs/seg"
FOLDS = {0: (["2018-2", "2017-C"], (-2000, -1000)), 1: (["2018-4", "2017-A", "2017-B"], (-1000, 0)),
         2: (["2018-5", "2017-F"], (0, 1000)), 3: (["2017-G", "2017-E"], (1000, 2001))}
NC = 5
PATCH = 384
DEV = torch.device("mps" if torch.backends.mps.is_available() else "cpu")


# ---------------------------------------------------------------------------------------------- data
def meta():
    return json.loads((DATA / "meta.json").read_text())


def split(fold):
    animals, (lo, hi) = FOLDS[fold]
    tr, te = [], []
    for m in meta():
        if m["source"].startswith("IF"):
            (te if m["animal"] in animals else tr).append(m)
        else:
            (te if lo <= m["offset_um"] < hi else tr).append(m)
    return tr, te


def load(mid):
    Z = np.load(DATA / f"{mid}.npz")
    return Z["X"].astype(np.float32), Z["Y"]


class Sampler:
    """random 1.5x-patch crops around tissue cells; IF and Allen drawn half and half."""

    def __init__(self, items, if_frac=0.5, seed=0):
        self.rng = np.random.default_rng(seed)
        self.data = {}
        for m in items:
            X, Y = load(m["id"])
            t = np.argwhere(X[4] > 0.5)
            self.data[m["id"]] = (X, Y, t, m["source"].startswith("IF"))
        self.ifs = [k for k, v in self.data.items() if v[3]]
        self.al = [k for k, v in self.data.items() if not v[3]]
        self.if_frac = if_frac if self.ifs and self.al else (1.0 if self.ifs else 0.0)

    def batch(self, n, size):
        Xs, Ys = [], []
        for _ in range(n):
            pool = self.ifs if self.rng.random() < self.if_frac else self.al
            X, Y, t, _ = self.data[pool[self.rng.integers(len(pool))]]
            c = t[self.rng.integers(len(t))]
            H, W = Y.shape
            r0, c0 = int(c[0]) - size // 2, int(c[1]) - size // 2
            x = np.zeros((X.shape[0], size, size), np.float32)
            y = np.zeros((size, size), np.uint8)
            a0, b0 = max(r0, 0), max(c0, 0)
            a1, b1 = min(r0 + size, H), min(c0 + size, W)
            x[:, a0 - r0:a1 - r0, b0 - c0:b1 - c0] = X[:, a0:a1, b0:b1]
            y[a0 - r0:a1 - r0, b0 - c0:b1 - c0] = Y[a0:a1, b0:b1]
            Xs.append(x)
            Ys.append(y)
        return torch.from_numpy(np.stack(Xs)), torch.from_numpy(np.stack(Ys))


# ---------------------------------------------------------------------------------------------- augmentation (GPU)
def smooth_field(n, h, w, scale, gen):
    """smooth random field in [0, 1] (n, 1, h, w) with features about h / scale wide."""
    s = max(2, int(scale))
    f = torch.rand((n, 1, s, s), generator=gen, device="cpu").to(DEV)
    f = Fnn.interpolate(f, size=(h, w), mode="bicubic", align_corners=False)
    return f.clamp(0, 1)


def augment(x, y, gen, strength=1.0):
    """x (n, 7, S, S), y (n, S, S) on DEV; returns PATCH-sized augmented crops."""
    n, C, S, _ = x.shape
    rnd = lambda *sh: torch.rand(sh, generator=gen).to(DEV)
    # geometry: rotation, scale, flip, via one affine grid
    th = rnd(n) * 2 * math.pi
    sc = torch.exp((rnd(n) - 0.5) * 2 * math.log(1.35))            # 0.74 .. 1.35
    fl = torch.where(rnd(n) < 0.5, -1.0, 1.0)
    cos, sin = torch.cos(th) * sc, torch.sin(th) * sc
    k = PATCH / S
    A = torch.zeros(n, 2, 3, device=DEV)
    A[:, 0, 0], A[:, 0, 1] = cos * k * fl, -sin * k
    A[:, 1, 0], A[:, 1, 1] = sin * k * fl, cos * k
    grid = Fnn.affine_grid(A, (n, C, PATCH, PATCH), align_corners=False)
    x = Fnn.grid_sample(x, grid, mode="bilinear", padding_mode="zeros", align_corners=False)
    y = Fnn.grid_sample(y[:, None].float(), grid, mode="nearest", padding_mode="zeros", align_corners=False)[:, 0].long()
    x[:, 4] = (x[:, 4] > 0.5).float()
    st = x[:, :4]
    # tears: a smooth blob of tissue removed (the label becomes background)
    tear = (smooth_field(n, PATCH, PATCH, 6, gen) > 0.88) & (rnd(n, 1, 1, 1) < 0.25 * strength)
    tear = tear[:, 0]
    # missing channels: NeuN and p27 dropped together (nuclei-only data) or one at a time
    isif = x[:, 5].amax(dim=(1, 2)) > 0.5
    drop_both = (rnd(n) < 0.45 * strength) & isif
    drop2 = ((rnd(n) < 0.15 * strength) & isif) | drop_both
    drop3 = ((rnd(n) < 0.15 * strength) & isif) | drop_both
    st[:, 2] = st[:, 2] * (~drop2).float()[:, None, None]
    st[:, 3] = st[:, 3] * (~drop3).float()[:, None, None]
    x[:, 5] = x[:, 5] * (~drop_both).float()[:, None, None]
    # contrast / offset per stain channel
    gain = 0.6 + 0.9 * rnd(n, 4, 1, 1) * strength + (1 - strength) * 0.4
    off = (rnd(n, 4, 1, 1) - 0.5) * 0.4 * strength
    tis = x[:, 4:5]
    st = (st * gain + off) * tis
    # bleach: within a smooth region the stain contrast collapses toward 0 (and a dim offset)
    for c in range(4):
        on = (rnd(n, 1, 1, 1) < 0.5 * strength).float()
        m = smooth_field(n, PATCH, PATCH, 4 + 6 * float(rnd(1)), gen)
        thr = 0.35 + 0.5 * rnd(n, 1, 1, 1)
        m = ((m - thr) / 0.08).clamp(0, 1) * on
        alpha = 0.05 + 0.35 * rnd(n, 1, 1, 1)
        st[:, c:c + 1] = st[:, c:c + 1] * (1 - m) + m * (st[:, c:c + 1] * alpha - 0.3 * rnd(n, 1, 1, 1)) * tis
    # blur and noise
    if strength > 0:
        sig = float(rnd(1)) * 1.5 * strength
        if sig > 0.3:
            ks = int(2 * math.ceil(2.5 * sig) + 1)
            g1 = torch.exp(-((torch.arange(ks, device=DEV) - ks // 2) ** 2) / (2 * sig * sig))
            g1 = (g1 / g1.sum()).float()
            st = Fnn.conv2d(st.reshape(-1, 1, PATCH, PATCH), g1.view(1, 1, 1, ks), padding=(0, ks // 2))
            st = Fnn.conv2d(st, g1.view(1, 1, ks, 1), padding=(ks // 2, 0)).reshape(n, 4, PATCH, PATCH)
        st = st + torch.randn(st.shape, generator=gen).to(DEV) * (0.15 * strength * rnd(n, 1, 1, 1))
    st = st * tis
    tm = tear[:, None].float()
    x = torch.cat([st, x[:, 4:]], 1) * (1 - tm)
    y = torch.where(tear, torch.zeros_like(y), y)
    return x, y


# ---------------------------------------------------------------------------------------------- model
class Block(nn.Module):
    def __init__(self, a, b):
        super().__init__()
        self.f = nn.Sequential(nn.Conv2d(a, b, 3, padding=1, bias=False), nn.BatchNorm2d(b), nn.ReLU(inplace=True),
                               nn.Conv2d(b, b, 3, padding=1, bias=False), nn.BatchNorm2d(b), nn.ReLU(inplace=True))

    def forward(self, x):
        return self.f(x)


class UNet(nn.Module):
    def __init__(self, cin=7, nc=NC, w=(32, 64, 128, 256, 384, 384)):
        super().__init__()
        self.enc = nn.ModuleList()
        a = cin
        for b in w:
            self.enc.append(Block(a, b))
            a = b
        self.dec = nn.ModuleList()
        for i in range(len(w) - 1, 0, -1):
            self.dec.append(Block(w[i] + w[i - 1], w[i - 1]))
        self.head = nn.Conv2d(w[0], nc, 1)

    def forward(self, x):
        skips = []
        for i, e in enumerate(self.enc):
            x = e(x)
            if i < len(self.enc) - 1:
                skips.append(x)
                x = Fnn.max_pool2d(x, 2)
        for d in self.dec:
            s = skips.pop()
            x = Fnn.interpolate(x, size=s.shape[-2:], mode="bilinear", align_corners=False)
            x = d(torch.cat([x, s], 1))
        return self.head(x)


def loss_fn(logits, y):
    ce = Fnn.cross_entropy(logits, y, ignore_index=255)
    p = torch.softmax(logits, 1)
    valid = (y != 255)
    yy = torch.where(valid, y, torch.zeros_like(y))
    oh = Fnn.one_hot(yy, NC).permute(0, 3, 1, 2).float() * valid[:, None]
    p = p * valid[:, None]
    inter = (p * oh).sum((0, 2, 3))
    den = p.sum((0, 2, 3)) + oh.sum((0, 2, 3))
    dice = 1 - (2 * inter + 1) / (den + 1)
    return ce + 0.5 * dice[1:].mean()


# ---------------------------------------------------------------------------------------------- training
def train(fold, iters=4000, use_allen=True, bs=8, lr=2e-3, seed=0, tag=None):
    torch.manual_seed(seed)
    tr, te = split(fold)
    if not use_allen:
        tr = [m for m in tr if m["source"].startswith("IF")]
    tag = tag or f"fold{fold}" + ("" if use_allen else "_noallen")
    smp = Sampler(tr, seed=seed)
    net = UNet().to(DEV)
    opt = torch.optim.AdamW(net.parameters(), lr=lr, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.OneCycleLR(opt, max_lr=lr, total_steps=iters, pct_start=0.1)
    gen = torch.Generator().manual_seed(seed)
    S = int(PATCH * 1.5)
    t0 = time.time()
    log = []
    net.train()
    for it in range(1, iters + 1):
        x, y = smp.batch(bs, S)
        x, y = augment(x.to(DEV), y.to(DEV), gen)
        out = net(x)
        loss = loss_fn(out, y)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        opt.step()
        sched.step()
        log.append(float(loss))
        if it % 200 == 0 or it == 1:
            print(f"[{tag}] it {it} loss {np.mean(log[-200:]):.4f}  {time.time() - t0:.0f}s", flush=True)
    (OUT / "models").mkdir(parents=True, exist_ok=True)
    torch.save(dict(state=net.state_dict(), fold=fold, iters=iters, use_allen=use_allen), OUT / "models" / f"{tag}.pt")
    return net


# ---------------------------------------------------------------------------------------------- inference
@torch.no_grad()
def predict(net, X, tta=True):
    """class probabilities (NC, H, W) for a whole section; pads to a multiple of 32; flip TTA."""
    net.eval()
    C, H, W = X.shape
    Hp, Wp = (H + 31) // 32 * 32, (W + 31) // 32 * 32
    x = torch.zeros(1, C, Hp, Wp)
    x[0, :, :H, :W] = torch.from_numpy(X)
    x = x.to(DEV)
    flips = [(), (3,), (2,), (2, 3)] if tta else [()]
    P = 0
    for f in flips:
        xi = torch.flip(x, f) if f else x
        p = torch.softmax(net(xi), 1)
        P = P + (torch.flip(p, f) if f else p)
    P = (P / len(flips))[0, :, :H, :W].cpu().numpy()
    return P


def load_net(path):
    ck = torch.load(path, map_location="cpu")
    net = UNet()
    net.load_state_dict(ck["state"])
    return net.to(DEV)


# ---------------------------------------------------------------------------------------------- damage for testing
def damage(X, kind, seed=0):
    """test-time damage: 'clean', 'nuclei' (no NeuN / p27), 'bleach' (nuclei only, stain contrast collapsed over
    about half of the tissue in large patches), 'bleach_noise' (+ noise 0.2 and 6 um blur)."""
    X = X.copy()
    if kind == "clean":
        return X
    X[2:4] = 0
    X[5] = 0
    if kind == "nuclei":
        return X
    rng = np.random.default_rng(seed)
    from scipy import ndimage as ndi
    H, W = X.shape[1:]
    f = ndi.zoom(rng.random((6, 6)), (H / 6, W / 6), order=3)[:H, :W]
    tis = X[4] > 0.5
    thr = np.quantile(f[tis], 0.5)
    m = np.clip((f - thr) / 0.05, 0, 1)
    for c in (0, 1):
        X[c] = (X[c] * (1 - m) + m * (X[c] * 0.15 - 0.2)) * tis
    if kind == "bleach_noise":
        for c in (0, 1):
            X[c] = (ndi.gaussian_filter(X[c], 1.5) + rng.normal(0, 0.2, X[c].shape)) * tis
    return X


def scores(pred, Y):
    v = Y != 255
    out = dict(acc=float(np.mean(pred[v] == Y[v])))
    for c, nm in zip((1, 2, 3, 4), ("egl", "ml", "igl", "wm")):
        a, b = (pred == c) & v, (Y == c)
        out[nm] = float(2 * (a & b).sum() / max(a.sum() + b.sum(), 1))
    lay = v & (Y > 0)
    out["acc_layers"] = float(np.mean(pred[lay] == Y[lay]))
    from scipy import ndimage as ndi
    a, b = pred == 1, Y == 1
    if a.any() and b.any():
        out["egl_dist_um"] = float(0.5 * (ndi.distance_transform_edt(~b)[a].mean() + ndi.distance_transform_edt(~a)[b].mean()) * 4.0)
    return out


def evaluate(fold, tag=None):
    tag = tag or f"fold{fold}"
    net = load_net(OUT / "models" / f"{tag}.pt")
    _, te = split(fold)
    res = []
    for m in te:
        X, Y = load(m["id"])
        r = dict(id=m["id"], source=m["source"], genotype=m.get("genotype"), fold=fold, tag=tag)
        for kind in ("clean", "nuclei", "bleach", "bleach_noise"):
            if m["source"].startswith("Allen") and kind == "nuclei":
                continue
            P = predict(net, damage(X, kind))
            pred = np.argmax(P, 0).astype(np.uint8)
            r[kind] = scores(pred, Y)
            if kind == "clean" or kind == "bleach":
                (OUT / "pred").mkdir(parents=True, exist_ok=True)
                np.savez_compressed(OUT / "pred" / f"{tag}_{m['id']}_{kind}.npz", pred=pred,
                                    conf=np.max(P, 0).astype(np.float16))
        res.append(r)
        print(m["id"], {k: round(r[k]["acc_layers"], 3) for k in ("clean", "nuclei", "bleach", "bleach_noise") if k in r}, flush=True)
    (OUT / f"eval_{tag}.json").write_text(json.dumps(res, indent=0))
    return res


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "train":
        fold = int(sys.argv[2])
        iters = int(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[3].isdigit() else 4000
        train(fold, iters, use_allen="--no-allen" not in sys.argv)
    elif cmd == "eval":
        evaluate(int(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else None)
    elif cmd == "bench":
        tr, _ = split(0)
        smp = Sampler(tr[:30])
        net = UNet().to(DEV)
        opt = torch.optim.AdamW(net.parameters(), lr=1e-3)
        gen = torch.Generator().manual_seed(0)
        print("params", sum(p.numel() for p in net.parameters()) / 1e6, "M")
        t0 = time.time()
        for i in range(10):
            x, y = smp.batch(8, int(PATCH * 1.5))
            x, y = augment(x.to(DEV), y.to(DEV), gen)
            loss = loss_fn(net(x), y)
            opt.zero_grad()
            loss.backward()
            opt.step()
            if DEV.type == "mps":
                torch.mps.synchronize()
            print(i, round(float(loss), 3), round(time.time() - t0, 2), flush=True)
