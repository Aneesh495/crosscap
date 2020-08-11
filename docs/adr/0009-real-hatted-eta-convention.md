# ADR 0009: Real Hatted Dedekind Eta Convention for Open/Closed Crosscap Channels

## Status
Accepted

## Context
In open-descendant worldsheet computations, $\tau_{\mathcal{M}} = \frac{1}{2} + i t$ introduces a complex phase $e^{i\pi/24}$ in $\eta(\tau_{\mathcal{M}})$ that cancels in real partition traces, leading to sign/phase ambiguities across textbook conventions.

## Decision
Freeze the real hatted Dedekind eta convention $\hat{\eta}(\frac{1}{2} + i t) = e^{-\pi t/12} \prod_{n=1}^\infty (1 - (-1)^n e^{-2\pi n t})$ with $q_{\mathrm{open}} = e^{-2\pi t}$ and open-to-closed modulus $l_{\mathrm{closed}} = \frac{1}{4t}$, verifying $\hat{\eta}(\frac{1}{2} + it) = (2t)^{-1/2} \hat{\eta}(\frac{1}{2} + \frac{i}{4t})$ independently in `DdReal` and 80-digit `mpmath`.

## Consequences
- Eliminates complex phase ambiguity in scalar open/closed Mobius traces.
- Matches the Fock-space boundary/crosscap state overlap $\langle B | q^{L_0 + \tilde{L}_0 - 1/12} | C \rangle$ level by level.
