"""CUDA acceleration of deterministic RK4 and posterior/KL algebra.

No changes to RNG calls, minibatches, float32 precision, RK4 step counts,
parameters or checkpoint keys. Enabled on local and HPC CUDA workers.
"""
import types
import torch
from local_runtime import compile_enabled


def enable(model):
    if not compile_enabled() or model.device.type != 'cuda':
        return model
    import os
    if hasattr(model, '_local_rk4_enabled'):
        return model
    def eager(h, step, t0, tm, t1):
        def drift(state, time_term):
            return model.vector_output(model.vector_field(state) + time_term)
        k1 = drift(h, t0)
        k2 = drift(h + step*k1/2, tm)
        k3 = drift(h + step*k2/2, tm)
        k4 = drift(h + step*k3, t1)
        return h + step*(k1 + 2*k2 + 2*k3 + k4)/6
    compiled = torch.compile(eager, fullgraph=True, dynamic=True)
    failed = False
    def integrate(self, h, age, elapsed, context, steps=None):
        nonlocal failed
        if self.model_cfg['no_ode']:
            return h
        if steps is None:
            steps = self._step_count(float(elapsed.detach().max()) if elapsed.numel() else 0.0)
        if not steps:
            return h
        dt = elapsed / steps
        step = dt.unsqueeze(-1)
        grid = [age]
        for _ in range(steps):
            current = grid[-1]
            grid.extend((current + dt/2, current + dt))
        ages = self.age_encoder(torch.stack(grid))
        forcing = self.vector_context(torch.cat((context.expand(len(grid), -1, -1), ages), -1))
        for j in range(steps):
            args = (h, step, forcing[2*j], forcing[2*j+1], forcing[2*j+2])
            if failed:
                h = eager(*args)
            else:
                try:
                    h = compiled(*args)
                except Exception as exc:
                    # Only deterministic computation has occurred: retry safely.
                    failed = True
                    print(f'[flux] RK4 compilation unavailable; using eager kernel: {exc}', flush=True)
                    h = eager(*args)
        return h
    model._integrate = types.MethodType(integrate, model)
    # Keep dropout and stochastic draws eager and in exactly the original order.
    # Fuse only the deterministic posterior algebra and recurrent/KL update.
    def posterior(pm, pl, cm, cl, gate):
        return ((1-gate)*pm + gate*cm,
                torch.log((1-gate)*pl.exp() + gate*cl.exp()))
    def finish(h, old_z, proposed_h, proposed_z, present, qm, ql, pm, pl):
        has = present.unsqueeze(-1)
        raw = model._kl(qm, ql, pm, pl)
        a = float(model.model_cfg['kl_balance'])
        balanced = (a*model._kl(qm.detach(), ql.detach(), pm, pl)
                    + (1-a)*model._kl(qm, ql, pm.detach(), pl.detach()))
        balanced = balanced.clamp_min(float(model.model_cfg['free_nats']))
        return torch.where(has, proposed_h, h), torch.where(has, proposed_z, old_z), raw*present, balanced*present
    def guarded(fn):
        optimized = torch.compile(fn, fullgraph=True, dynamic=True)
        broken = False
        def call(*args):
            nonlocal broken
            if not broken:
                try: return optimized(*args)
                except Exception as exc:
                    broken = True
                    print(f'[flux] {fn.__name__} compiler fallback: {exc}', flush=True)
            return fn(*args)
        return call
    mixed, update = guarded(posterior), guarded(finish)
    def observe(self, state, observation, present, sample, *, age_emb=None, prior=None):
        h, context, age = state['h'], state['context'], state['age']
        if age_emb is None: age_emb = self.age_encoder(age)
        pm, pl = prior if prior is not None else self._normal(
            self.prior_net(torch.cat((h, context, age_emb), -1)))
        posterior_input = torch.cat((h, context, age_emb, observation), -1)
        cm, cl = self._normal(self.posterior_net(posterior_input))
        gate = torch.sigmoid(self.posterior_gate(posterior_input))
        qm, ql = mixed(pm, pl, cm, cl, gate)
        proposed_z = self._sample(qm, ql, sample)
        proposed_h = h if self.model_cfg['no_update'] else self.jump(
            torch.cat((observation, proposed_z, context, age_emb), -1), h)
        nh, nz, raw, balanced = update(h, state['z'], proposed_h, proposed_z, present, qm, ql, pm, pl)
        return {**state, 'h':nh, 'z':nz}, raw, balanced
    model._observe = types.MethodType(observe, model)
    model._local_rk4_enabled = True
    print('[flux] CUDA: compiled float32 RK4 and recurrent/KL algebra; first batch includes compilation', flush=True)
    return model
