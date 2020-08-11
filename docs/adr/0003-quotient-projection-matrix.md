# ADR 0003: Uncut-Sheet Quotient Projection Matrix P^T A P for Seam Constraints

## Status
Accepted

## Context
Assembling a twisted scalar ($\phi(\sigma, L) = -\phi(W-\sigma, 0)$) directly on glued mesh indices risks self-cancellation at the midpoint $\sigma = W/2$ when $n_\sigma$ is even and complicates finite-element element orientation bookkeeping.

## Decision
Assemble raw element stiffness $K_{\mathrm{raw}}$ and mass $M_{\mathrm{raw}}$ on the uncut fundamental rectangle $[0, W] \times [0, L]$ and enforce quotient identification, field twist $\eta \in \{+1, -1\}$, and Dirichlet boundary elimination via an explicit sparse projection matrix $P$ computing $K = P^T K_{\mathrm{raw}} P$ and $M = P^T M_{\mathrm{raw}} P$.

## Consequences
- Uniformly handles Dirichlet, Neumann, Periodic, Untwisted, Twisted, even/odd $n_\sigma$, and arbitrary seam offsets $\tau_{\mathrm{seam}}$.
- Enables direct evaluation of seam constraint residuals via $P u$.
- Introduces one sparse triple-product step at assembly time.
