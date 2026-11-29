# Gaussian Wave Packet over Time

An animated simulation of a quantum particle (a Gaussian wave packet) moving through space and hitting a potential barrier. It solves the time-dependent Schrödinger equation numerically.

## What you see

- **Blue:** real part of the wave function ψ(x, t)
- **Red:** imaginary part of ψ
- **Black:** probability density |ψ|², i.e. where the particle is likely to be
- **Green dotted:** the potential barrier V(x) (height 2, between x = 2 and x = 3)

The packet starts at x = 0 moving right, spreads out over time, and partly reflects off and partly tunnels through the barrier.

## The physics

The starting state is a Gaussian multiplied by a plane wave, which gives it momentum:

ψ(x, 0) = exp(−(x − x₀)² / 2σ²) · exp(i k₀ x), normalized so that ∫|ψ|² dx = 1

with x₀ = 0, σ = 1 and k₀ = 2 (units where ħ = m = 1).

It is evolved with the **split-step Fourier method**. Each time step (dt = 0.01) applies half a step of the potential in position space, a full kinetic-energy step in momentum space (using an FFT), then the other half step of potential. This keeps the total probability at 1.

Before the animation starts, the script runs 1,000 free-particle steps and prints the norm after each one, as a check that probability is conserved.

## Run it

Needs Python 3.9+.

```bash
pip install -r requirements.txt
python Gaussian.py
```

## Related

- [Gaussian-Wave-Packet-Collision-1](https://github.com/KassanaGujar/Gaussian-Wave-Packet-Collision-1): two packets colliding head-on at a barrier
- [Plotting-Bose-Einstein-function](https://github.com/KassanaGujar/Plotting-Bose-Einstein-function)
