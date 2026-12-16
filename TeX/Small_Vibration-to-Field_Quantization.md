# From Multivariable Taylor Expansions to Quantum Phonon Field Theory and Debye Thermodynamics

**Abstract**  
This monograph presents a self-contained mathematical and physical progression from local multivariable calculus to condensed matter quantum field theory and statistical thermodynamics. Starting from the general multivariable Taylor series, we linearize the dynamics of coupled mechanical systems around stable equilibrium configurations, establish the spectral theorem and $\mathbf{T}$-orthogonality of normal modes, and construct the canonical transformation to decoupled harmonic oscillators. Promoting these normal coordinates to non-commuting operators yields the Fock-space description of quantized lattice vibrations. Passing to the continuous elastic limit ($N \to \infty$, $a \to 0$) produces the $(1+1)$-dimensional scalar phonon field theory with explicit Planck constant ($\hbar$) dependence. Finally, applying canonical ensemble statistical mechanics to the second-quantized phonon Hamiltonian yields the exact Debye heat capacity integrals and their asymptotic scaling laws in one and three spatial dimensions.

---

## Table of Contents

1. [Multivariable Taylor Series and Local Quadratic Approximations](#1-multivariable-taylor-series-and-local-quadratic-approximations)
2. [Lagrangian Formulation of Small Oscillations and the Secular Equation](#2-lagrangian-formulation-of-small-oscillations-and-the-secular-equation)
3. [Spectral Theory of $\mathbf{T}$-Orthogonality and Decoupled Normal Coordinates](#3-spectral-theory-of-mathbf{t}-orthogonality-and-decoupled-normal-coordinates)
4. [Generalization to $N$ Degrees of Freedom and Canonical Quantization](#4-generalization-to-n-degrees-of-freedom-and-canonical-quantization)
5. [Continuum Limit and Second-Quantized Scalar Phonon Field Theory](#5-continuum-limit-and-second-quantized-scalar-phonon-field-theory)
6. [Statistical Mechanics of the Phonon Gas and Debye Heat Capacity](#6-statistical-mechanics-of-the-phonon-gas-and-debye-heat-capacity)

---

## 1. Multivariable Taylor Series and Local Quadratic Approximations

### 1.1 General Formulation in $\mathbb{R}^n$

Let $f: U \subseteq \mathbb{R}^n \to \mathbb{R}$ be a smooth scalar-valued function of $n$ variables $\mathbf{x} = (x_1, x_2, \dots, x_n)^\top$ possessing continuous partial derivatives of all required orders in an open neighborhood $U$ of an expansion point $\mathbf{a} = (a_1, a_2, \dots, a_n)^\top$. Defining the displacement vector $\mathbf{h} = \mathbf{x} - \mathbf{a}$, the infinite multivariable Taylor series is written compactly using multi-index notation.

Let $\boldsymbol{\alpha} = (\alpha_1, \alpha_2, \dots, \alpha_n) \in \mathbb{N}_0^n$ be an $n$-tuple of non-negative integers with order $|\boldsymbol{\alpha}| = \sum_{i=1}^n \alpha_i$, factorial $\boldsymbol{\alpha}! = \prod_{i=1}^n \alpha_i!$, monomial $\mathbf{h}^{\boldsymbol{\alpha}} = \prod_{i=1}^n h_i^{\alpha_i}$, and mixed partial derivative operator:

$$D^{\boldsymbol{\alpha}} f(\mathbf{a}) \equiv \left.\frac{\partial^{|\boldsymbol{\alpha}|} f(\mathbf{x})}{\partial x_1^{\alpha_1} \partial x_2^{\alpha_2} \cdots \partial x_n^{\alpha_n}}\right|_{\mathbf{x}=\mathbf{a}}$$

The Taylor expansion of $f$ about $\mathbf{a}$ is given by:

$$f(\mathbf{a} + \mathbf{h}) = \sum_{|\boldsymbol{\alpha}| = 0}^{\infty} \frac{D^{\boldsymbol{\alpha}} f(\mathbf{a})}{\boldsymbol{\alpha}!} \mathbf{h}^{\boldsymbol{\alpha}} = \sum_{k=0}^{\infty} \frac{1}{k!} \left( \sum_{i=1}^{n} h_i \frac{\partial}{\partial x_i} \right)^k f(\mathbf{a})$$

Truncating this series at second order yields the quadratic local approximation in matrix-vector form:

$$f(\mathbf{a} + \mathbf{h}) \approx f(\mathbf{a}) + \nabla f(\mathbf{a})^\top \mathbf{h} + \frac{1}{2} \mathbf{h}^\top \mathbf{H}_f(\mathbf{a}) \mathbf{h}$$

where $\nabla f(\mathbf{a})$ is the gradient column vector with components $(\nabla f)_i = \left.\frac{\partial f}{\partial x_i}\right|_{\mathbf{a}}$, and $\mathbf{H}_f(\mathbf{a})$ is the symmetric $n \times n$ Hessian matrix with entries $(\mathbf{H}_f)_{ij} = \left.\frac{\partial^2 f}{\partial x_i \partial x_j}\right|_{\mathbf{a}} = (\mathbf{H}_f)_{ji}$ (by Schwarz's theorem on the equality of mixed partial derivatives).

### 1.2 Expansion of Potential Energy Around Mechanical Equilibrium

Consider a conservative mechanical system described by two generalized coordinates $(q_1, q_2)$ with smooth potential energy function $V(q_1, q_2)$. Let $\mathbf{q}^{(0)} = (q_1^{(0)}, q_2^{(0)})^\top$ denote an equilibrium configuration, and define small generalized displacements $\eta_j$ via:

$$\eta_j \equiv q_j - q_j^{(0)} \iff q_j = q_j^{(0)} + \eta_j \qquad (j = 1, 2)$$

Expanding $V(q_1, q_2)$ in a multivariable Taylor series around $\mathbf{q}^{(0)}$ gives:

$$V(q_1, q_2) = V(q_1^{(0)}, q_2^{(0)}) + \sum_{j=1}^{2} \left.\frac{\partial V}{\partial q_j}\right|_{0} \eta_j + \frac{1}{2!} \sum_{j=1}^{2} \sum_{k=1}^{2} \left.\frac{\partial^2 V}{\partial q_j \partial q_k}\right|_{0} \eta_j \eta_k + \mathcal{O}(\eta^3)$$

where the subscript $|_0$ indicates evaluation at $\mathbf{q}^{(0)}$. Three physical simplifications immediately follow:

1. **Vanishing First-Order Terms:** At mechanical equilibrium, all generalized forces vanish identically:
   $$Q_j^{(0)} = -\left.\frac{\partial V}{\partial q_j}\right|_{0} = 0 \qquad (j = 1, 2)$$
2. **Gauge Freedom of Reference Energy:** The constant equilibrium potential $V_0 \equiv V(q_1^{(0)}, q_2^{(0)})$ contributes nothing to the equations of motion and may be set to zero ($V_0 = 0$) by shifting the zero-point reference level.
3. **Stiffness Matrix Definition:** Define the real, symmetric $2 \times 2$ Hessian (stiffness) matrix $\mathbf{V}$ with elements:
   $$V_{jk} \equiv \left.\frac{\partial^2 V}{\partial q_j \partial q_k}\right|_{0} = V_{kj}$$

Neglecting cubic and higher-order anharmonic terms $\mathcal{O}(\eta^3)$, the potential energy reduces to a homogeneous quadratic form:

$$V(\eta_1, \eta_2) \approx \frac{1}{2} \sum_{j=1}^{2} \sum_{k=1}^{2} V_{jk}\eta_j\eta_k = \frac{1}{2} V_{11}\eta_1^2 + V_{12}\eta_1\eta_2 + \frac{1}{2} V_{22}\eta_2^2 = \frac{1}{2}\boldsymbol{\eta}^\top \mathbf{V}\boldsymbol{\eta}$$

where $\boldsymbol{\eta} = (\eta_1, \eta_2)^\top$. For $\mathbf{q}^{(0)}$ to represent a **stable** equilibrium (strict local minimum of $V$), $\mathbf{V}$ must be strictly positive definite, requiring $V_{11} > 0$ and $\det \mathbf{V} = V_{11}V_{22} - V_{12}^2 > 0$.

---

## 2. Lagrangian Formulation of Small Oscillations and the Secular Equation

### 2.1 Quadratic Expansion of Kinetic Energy

For a mechanical system subject to scleronomic (time-independent) holonomic constraints, the kinetic energy $T$ is a homogeneous quadratic function of the generalized velocities $\dot{q}_j$:

$$T(q_1, q_2, \dot{q}_1, \dot{q}_2) = \frac{1}{2} \sum_{j=1}^{2} \sum_{k=1}^{2} m_{jk}(q_1, q_2)\,\dot{q}_j \dot{q}_k$$

where the configuration-dependent inertia coefficients are symmetric ($m_{jk} = m_{kj}$). Substituting $q_j = q_j^{(0)} + \eta_j$ yields $\dot{q}_j = \dot{\eta}_j$. Expanding $m_{jk}(q_1, q_2)$ about $\mathbf{q}^{(0)}$ gives:

$$m_{jk}(q_1, q_2) = m_{jk}(q_1^{(0)}, q_2^{(0)}) + \sum_{l=1}^{2} \left.\frac{\partial m_{jk}}{\partial q_l}\right|_{0} \eta_l + \mathcal{O}(\eta^2)$$

Because the velocity product $\dot{\eta}_j\dot{\eta}_k$ is already second order in small quantities, any linear correction $\eta_l \dot{\eta}_j \dot{\eta}_k$ is third order ($\mathcal{O}(\eta\dot{\eta}^2)$) and must be discarded for consistency with the quadratic potential truncation. Defining the constant equilibrium mass matrix $\mathbf{T}$ with components:

$$T_{jk} \equiv m_{jk}(q_1^{(0)}, q_2^{(0)}) = T_{kj}$$

the quadratic kinetic energy takes the form:

$$T(\dot{\eta}_1, \dot{\eta}_2) \approx \frac{1}{2} \sum_{j=1}^{2} \sum_{k=1}^{2} T_{jk}\dot{\eta}_j\dot{\eta}_k = \frac{1}{2}\dot{\boldsymbol{\eta}}^\top \mathbf{T}\dot{\boldsymbol{\eta}}, \qquad \mathbf{T} = \begin{pmatrix} T_{11} & T_{12} \\ T_{12} & T_{22} \end{pmatrix}$$

Because kinetic energy is strictly positive for any non-zero velocity vector $\dot{\boldsymbol{\eta}} \neq \mathbf{0}$, $\mathbf{T}$ is guaranteed to be a real, symmetric, **positive-definite** matrix ($\det \mathbf{T} = T_{11}T_{22} - T_{12}^2 > 0$).

### 2.2 Linearized Euler-Lagrange Equations

Constructing the quadratic Lagrangian $L = T - V$:

$$L(\boldsymbol{\eta}, \dot{\boldsymbol{\eta}}) = \frac{1}{2} \sum_{j=1}^{2} \sum_{k=1}^{2} \left( T_{jk}\dot{\eta}_j\dot{\eta}_k - V_{jk}\eta_j\eta_k \right)$$

we apply the Euler-Lagrange equations for each coordinate $\eta_i$ ($i = 1, 2$):

$$\frac{d}{dt}\left(\frac{\partial L}{\partial \dot{\eta}_i}\right) - \frac{\partial L}{\partial \eta_i} = 0$$

Using $\frac{\partial \dot{\eta}_j}{\partial \dot{\eta}_i} = \delta_{ij}$ and the symmetry $T_{ik} = T_{ki}$:

$$\frac{\partial L}{\partial \dot{\eta}_i} = \frac{1}{2} \sum_{j=1}^{2} \sum_{k=1}^{2} T_{jk}\left(\delta_{ij}\dot{\eta}_k + \dot{\eta}_j\delta_{ik}\right) = \sum_{k=1}^{2} T_{ik}\dot{\eta}_k$$

Analogously, using $V_{ik} = V_{ki}$:

$$\frac{\partial L}{\partial \eta_i} = -\frac{1}{2} \sum_{j=1}^{2} \sum_{k=1}^{2} V_{jk}\left(\delta_{ij}\eta_k + \eta_j\delta_{ik}\right) = -\sum_{k=1}^{2} V_{ik}\eta_k$$

Substituting both derivatives into the Euler-Lagrange equations yields a system of coupled, linear, homogeneous second-order differential equations:

$$\sum_{k=1}^{2} \left( T_{ik}\ddot{\eta}_k + V_{ik}\eta_k \right) = 0 \quad (i = 1, 2) \iff \mathbf{T}\ddot{\boldsymbol{\eta}} + \mathbf{V}\boldsymbol{\eta} = \mathbf{0}$$

### 2.3 Normal-Mode Ansatz and Secular Equation

To obtain synchronous oscillatory solutions in which all coordinates oscillate at a single characteristic angular frequency $\omega$, substitute the complex harmonic ansatz $\boldsymbol{\eta}(t) = \mathbf{a}e^{-i\omega t}$ (with physical displacements understood as $\operatorname{Re}[\boldsymbol{\eta}(t)]$):

$$-\omega^2 \mathbf{T}\mathbf{a}e^{-i\omega t} + \mathbf{V}\mathbf{a}e^{-i\omega t} = \mathbf{0} \implies \left(\mathbf{V} - \omega^2\mathbf{T}\right)\mathbf{a} = \mathbf{0}$$

Non-trivial amplitude vectors $\mathbf{a} \neq \mathbf{0}$ exist if and only if the coefficient matrix is singular, yielding the **secular (characteristic) equation**:

$$\det\left(\mathbf{V} - \omega^2\mathbf{T}\right) = \det \begin{pmatrix} V_{11} - \omega^2 T_{11} & V_{12} - \omega^2 T_{12} \\ V_{12} - \omega^2 T_{12} & V_{22} - \omega^2 T_{22} \end{pmatrix} = 0$$

Expanding this $2 \times 2$ determinant explicitly gives a quadratic polynomial in $\omega^2$:

$$(\det \mathbf{T})\,\omega^4 - \left(V_{11}T_{22} + V_{22}T_{11} - 2V_{12}T_{12}\right)\omega^2 + (\det \mathbf{V}) = 0$$

For a stable equilibrium ($\mathbf{V}$ positive definite), both roots $\omega_1^2, \omega_2^2$ are strictly positive, yielding real normal-mode frequencies $\omega_1, \omega_2 > 0$. Substituting each $\omega_\alpha^2$ ($\alpha = 1, 2$) back into $(\mathbf{V} - \omega_\alpha^2\mathbf{T})\mathbf{a}^{(\alpha)} = \mathbf{0}$ fixes the mode eigenvector direction:

$$\frac{a_2^{(\alpha)}}{a_1^{(\alpha)}} = -\frac{V_{11} - \omega_\alpha^2 T_{11}}{V_{12} - \omega_\alpha^2 T_{12}} = -\frac{V_{12} - \omega_\alpha^2 T_{12}}{V_{22} - \omega_\alpha^2 T_{22}}$$

By linearity, the general real solution is a superposition of the two normal modes:

$$\boldsymbol{\eta}(t) = C_1 \mathbf{a}^{(1)}\cos(\omega_1 t - \phi_1) + C_2 \mathbf{a}^{(2)}\cos(\omega_2 t - \phi_2)$$

---

## 3. Spectral Theory of $\mathbf{T}$-Orthogonality and Decoupled Normal Coordinates

### 3.1 Proof of $\mathbf{T}$-Orthogonality

Let $(\omega_\alpha^2, \mathbf{a}^{(\alpha)})$ and $(\omega_\beta^2, \mathbf{a}^{(\beta)})$ be two real eigenpairs of the generalized eigenvalue problem:

$$\mathbf{V}\mathbf{a}^{(\alpha)} = \omega_\alpha^2\mathbf{T}\mathbf{a}^{(\alpha)}, \qquad \mathbf{V}\mathbf{a}^{(\beta)} = \omega_\beta^2\mathbf{T}\mathbf{a}^{(\beta)}$$

Left-multiplying the $\alpha$-equation by $(\mathbf{a}^{(\beta)})^\top$ and the $\beta$-equation by $(\mathbf{a}^{(\alpha)})^\top$ produces two scalar identities:

$$(\mathbf{a}^{(\beta)})^\top \mathbf{V}\mathbf{a}^{(\alpha)} = \omega_\alpha^2 (\mathbf{a}^{(\beta)})^\top \mathbf{T}\mathbf{a}^{(\alpha)}$$

$$(\mathbf{a}^{(\alpha)})^\top \mathbf{V}\mathbf{a}^{(\beta)} = \omega_\beta^2 (\mathbf{a}^{(\alpha)})^\top \mathbf{T}\mathbf{a}^{(\beta)}$$

Taking the transpose of the second scalar equation and exploiting the symmetry of both matrices ($\mathbf{V}^\top = \mathbf{V}$ and $\mathbf{T}^\top = \mathbf{T}$):

$$(\mathbf{a}^{(\beta)})^\top \mathbf{V}\mathbf{a}^{(\alpha)} = \omega_\beta^2 (\mathbf{a}^{(\beta)})^\top \mathbf{T}\mathbf{a}^{(\alpha)}$$

Subtracting this from the first equation eliminates $\mathbf{V}$ identically:

$$\left(\omega_\alpha^2 - \omega_\beta^2\right) (\mathbf{a}^{(\beta)})^\top \mathbf{T}\mathbf{a}^{(\alpha)} = 0$$

* **Non-Degenerate Spectrum ($\omega_\alpha^2 \neq \omega_\beta^2$):** Dividing by $(\omega_\alpha^2 - \omega_\beta^2)$ yields **$\mathbf{T}$-orthogonality**:
  $$(\mathbf{a}^{(\beta)})^\top \mathbf{T}\mathbf{a}^{(\alpha)} = \sum_{j,k} T_{jk} a_j^{(\beta)} a_k^{(\alpha)} = 0 \qquad (\alpha \neq \beta)$$
* **Degenerate Spectrum ($\omega_\alpha^2 = \omega_\beta^2$):** Any linear combination of degenerate eigenvectors remains an eigenvector with the same eigenvalue, allowing construction of a $\mathbf{T}$-orthogonal basis via the Gram-Schmidt process with respect to the weighted inner product $\langle \mathbf{u}, \mathbf{v}\rangle_{\mathbf{T}} \equiv \mathbf{u}^\top \mathbf{T}\mathbf{v}$.
* **Simultaneous $\mathbf{V}$-Orthogonality:** Substituting $(\mathbf{a}^{(\beta)})^\top \mathbf{T}\mathbf{a}^{(\alpha)} = 0$ back into the eigenvalue relation immediately establishes:
  $$(\mathbf{a}^{(\beta)})^\top \mathbf{V}\mathbf{a}^{(\alpha)} = \omega_\alpha^2 (\mathbf{a}^{(\beta)})^\top \mathbf{T}\mathbf{a}^{(\alpha)} = 0 \qquad (\alpha \neq \beta)$$

### 3.2 Orthonormalization and Simultaneous Diagonalization

Because $\mathbf{T}$ is positive definite, $(\tilde{\mathbf{a}}^{(\alpha)})^\top \mathbf{T}\tilde{\mathbf{a}}^{(\alpha)} > 0$ for every non-zero eigenvector $\tilde{\mathbf{a}}^{(\alpha)}$. Normalizing each eigenvector according to:

$$\mathbf{a}^{(\alpha)} = \frac{\tilde{\mathbf{a}}^{(\alpha)}}{\sqrt{(\tilde{\mathbf{a}}^{(\alpha)})^\top \mathbf{T}\tilde{\mathbf{a}}^{(\alpha)}}}$$

enforces the **$\mathbf{T}$-orthonormality condition** and fixes the corresponding $\mathbf{V}$-norm:

$$(\mathbf{a}^{(\beta)})^\top \mathbf{T}\mathbf{a}^{(\alpha)} = \delta_{\beta\alpha}, \qquad (\mathbf{a}^{(\beta)})^\top \mathbf{V}\mathbf{a}^{(\alpha)} = \omega_\alpha^2 \delta_{\beta\alpha}$$

Assembling the normalized eigenvectors as columns of the $2 \times 2$ **modal matrix** $\mathbf{A} = \begin{pmatrix} \mathbf{a}^{(1)} & \mathbf{a}^{(2)} \end{pmatrix}$ with entries $A_{j\alpha} = a_j^{(\alpha)}$, these relations take the compact matrix form:

$$\mathbf{A}^\top \mathbf{T}\mathbf{A} = \mathbf{I}, \qquad \mathbf{A}^\top \mathbf{V}\mathbf{A} = \boldsymbol{\Omega}^2 \equiv \begin{pmatrix} \omega_1^2 & 0 \\ 0 & \omega_2^2 \end{pmatrix}$$

### 3.3 Transformation to Decoupled Normal Coordinates

Define the **normal coordinates** $\boldsymbol{\zeta}(t) = (\zeta_1(t), \zeta_2(t))^\top$ via the linear point transformation:

$$\boldsymbol{\eta}(t) = \mathbf{A}\boldsymbol{\zeta}(t) \iff \eta_j(t) = \sum_{\alpha=1}^{2} A_{j\alpha}\zeta_\alpha(t)$$

Since $(\det \mathbf{A})^2 \det \mathbf{T} = 1$, $\mathbf{A}$ is strictly invertible with $\boldsymbol{\zeta} = \mathbf{A}^{-1}\boldsymbol{\eta} = \mathbf{A}^\top \mathbf{T}\boldsymbol{\eta}$. Substituting $\boldsymbol{\eta} = \mathbf{A}\boldsymbol{\zeta}$ and $\dot{\boldsymbol{\eta}} = \mathbf{A}\dot{\boldsymbol{\zeta}}$ into the quadratic Lagrangian decouples the coordinates completely:

$$L(\boldsymbol{\zeta}, \dot{\boldsymbol{\zeta}}) = \frac{1}{2}\dot{\boldsymbol{\zeta}}^\top \left(\mathbf{A}^\top \mathbf{T}\mathbf{A}\right)\dot{\boldsymbol{\zeta}} - \frac{1}{2}\boldsymbol{\zeta}^\top \left(\mathbf{A}^\top \mathbf{V}\mathbf{A}\right)\boldsymbol{\zeta} = \sum_{\alpha=1}^{2} \frac{1}{2}\left(\dot{\zeta}_\alpha^2 - \omega_\alpha^2 \zeta_\alpha^2\right)$$

The Euler-Lagrange equations reduce to two uncoupled harmonic oscillator equations:

$$\ddot{\zeta}_\alpha + \omega_\alpha^2 \zeta_\alpha = 0 \qquad (\alpha = 1, 2)$$

---

## 4. Generalization to $N$ Degrees of Freedom and Canonical Quantization

### 4.1 $N$-Dimensional Spectral Theorem and Canonical Transformation

Consider now a scleronomic system with $N$ generalized displacements $\boldsymbol{\eta} = (\eta_1, \dots, \eta_N)^\top \in \mathbb{R}^N$, described by the quadratic Lagrangian:

$$L(\boldsymbol{\eta}, \dot{\boldsymbol{\eta}}) = \frac{1}{2}\dot{\boldsymbol{\eta}}^\top \mathbf{T}\dot{\boldsymbol{\eta}} - \frac{1}{2}\boldsymbol{\eta}^\top \mathbf{V}\boldsymbol{\eta}$$

where $\mathbf{T}, \mathbf{V} \in \mathbb{R}^{N \times N}$ are real symmetric matrices with $\mathbf{T}$ strictly positive definite. Because $\mathbf{T}$ admits a unique symmetric positive-definite square root $\mathbf{T}^{1/2}$, the $N$-dimensional generalized eigenvalue equation $(\mathbf{V} - \omega^2\mathbf{T})\mathbf{a} = \mathbf{0}$ transforms via $\tilde{\mathbf{a}} = \mathbf{T}^{1/2}\mathbf{a}$ into a standard real symmetric eigenvalue problem:

$$\left(\mathbf{T}^{-1/2}\mathbf{V}\mathbf{T}^{-1/2}\right)\tilde{\mathbf{a}} = \omega^2\tilde{\mathbf{a}}$$

By the real spectral theorem, there always exists a complete set of $N$ real eigenvectors $\{\mathbf{a}^{(\alpha)}\}_{\alpha=1}^N$ forming the $N \times N$ modal matrix $\mathbf{A} = \begin{pmatrix} \mathbf{a}^{(1)} & \cdots & \mathbf{a}^{(N)} \end{pmatrix}$ that simultaneously diagonalizes both matrices:

$$\mathbf{A}^\top \mathbf{T}\mathbf{A} = \mathbf{I}_N, \qquad \mathbf{A}^\top \mathbf{V}\mathbf{A} = \boldsymbol{\Omega}^2 \equiv \operatorname{diag}(\omega_1^2, \dots, \omega_N^2)$$

Under the normal-coordinate transformation $\boldsymbol{\eta} = \mathbf{A}\boldsymbol{\zeta}$, the canonical momenta conjugate to $\boldsymbol{\eta}$ and $\boldsymbol{\zeta}$ are:

$$\mathbf{p} = \frac{\partial L}{\partial \dot{\boldsymbol{\eta}}} = \mathbf{T}\dot{\boldsymbol{\eta}}, \qquad \boldsymbol{\pi} = \frac{\partial L}{\partial \dot{\boldsymbol{\zeta}}} = \dot{\boldsymbol{\zeta}}$$

Using $\dot{\boldsymbol{\eta}} = \mathbf{A}\boldsymbol{\pi}$ and $\mathbf{A}^\top \mathbf{T}\mathbf{A} = \mathbf{I}_N$, the momenta transform contragrediently:

$$\mathbf{p} = \mathbf{T}\mathbf{A}\boldsymbol{\pi} = (\mathbf{A}^\top)^{-1}\boldsymbol{\pi} \iff \boldsymbol{\pi} = \mathbf{A}^\top \mathbf{p}$$

Evaluating the fundamental Poisson brackets of $(\boldsymbol{\zeta}, \boldsymbol{\pi})$ with respect to $(\boldsymbol{\eta}, \mathbf{p})$ confirms that the transformation is strictly canonical:

$$\left\{\zeta_\alpha, \pi_\beta\right\}_{\boldsymbol{\eta}, \mathbf{p}} = \sum_{j=1}^{N} \left(\mathbf{A}^\top \mathbf{T}\right)_{\alpha j}\left(\mathbf{A}^\top\right)_{\beta j} = \left(\mathbf{A}^\top \mathbf{T}\mathbf{A}\right)_{\alpha\beta} = \delta_{\alpha\beta}$$

with $\{\zeta_\alpha, \zeta_\beta\} = 0$ and $\{\pi_\alpha, \pi_\beta\} = 0$. Performing the Legendre transformation $H = \boldsymbol{\pi}^\top \dot{\boldsymbol{\zeta}} - L$ yields $N$ decoupled unit-mass classical harmonic oscillators:

$$H(\boldsymbol{\zeta}, \boldsymbol{\pi}) = \sum_{\alpha=1}^{N} \frac{1}{2}\left(\pi_\alpha^2 + \omega_\alpha^2 \zeta_\alpha^2\right)$$

### 4.2 Canonical Quantization and Fock-Space Structure

Assuming a strictly stable equilibrium ($\omega_\alpha > 0$ for all $\alpha = 1, \dots, N$), we canonically quantize the system by promoting $(\zeta_\alpha, \pi_\alpha)$ to Hermitian operators $(\hat{\zeta}_\alpha, \hat{\pi}_\alpha)$ acting on $\mathcal{H} = \bigotimes_{\alpha=1}^N \mathcal{H}_\alpha$, replacing classical Poisson brackets via $\{\cdot, \cdot\} \to \frac{1}{i\hbar}[\cdot, \cdot]$:

$$\left[\hat{\zeta}_\alpha, \hat{\pi}_\beta\right] = i\hbar\,\delta_{\alpha\beta}, \qquad \left[\hat{\zeta}_\alpha, \hat{\zeta}_\beta\right] = 0, \qquad \left[\hat{\pi}_\alpha, \hat{\pi}_\beta\right] = 0$$

For each mode $\alpha \in \{1, \dots, N\}$, define dimensionless bosonic annihilation and creation operators:

$$\hat{a}_\alpha = \sqrt{\frac{\omega_\alpha}{2\hbar}}\left(\hat{\zeta}_\alpha + \frac{i}{\omega_\alpha}\hat{\pi}_\alpha\right), \qquad \hat{a}_\alpha^\dagger = \sqrt{\frac{\omega_\alpha}{2\hbar}}\left(\hat{\zeta}_\alpha - \frac{i}{\omega_\alpha}\hat{\pi}_\alpha\right)$$

which satisfy the Weyl-Heisenberg commutation algebra:

$$\left[\hat{a}_\alpha, \hat{a}_\beta^\dagger\right] = \delta_{\alpha\beta}, \qquad \left[\hat{a}_\alpha, \hat{a}_\beta\right] = 0, \qquad \left[\hat{a}_\alpha^\dagger, \hat{a}_\beta^\dagger\right] = 0$$

Inverting these expressions yields the quadrature operators:

$$\hat{\zeta}_\alpha = \sqrt{\frac{\hbar}{2\omega_\alpha}}\left(\hat{a}_\alpha + \hat{a}_\alpha^\dagger\right), \qquad \hat{\pi}_\alpha = -i\sqrt{\frac{\hbar\omega_\alpha}{2}}\left(\hat{a}_\alpha - \hat{a}_\alpha^\dagger\right)$$

Substituting into $\hat{H} = \sum_{\alpha=1}^N \frac{1}{2}(\hat{\pi}_\alpha^2 + \omega_\alpha^2 \hat{\zeta}_\alpha^2)$ diagonalizes the quantum Hamiltonian:

$$\hat{H} = \sum_{\alpha=1}^{N} \hbar\omega_\alpha\left(\hat{a}_\alpha^\dagger\hat{a}_\alpha + \frac{1}{2}\right) = \sum_{\alpha=1}^{N} \hbar\omega_\alpha\left(\hat{n}_\alpha + \frac{1}{2}\right), \qquad \hat{n}_\alpha \equiv \hat{a}_\alpha^\dagger\hat{a}_\alpha$$

The energy eigenstates are tensor-product Fock states $|n_1, \dots, n_N\rangle = \prod_{\alpha=1}^N \frac{(\hat{a}_\alpha^\dagger)^{n_\alpha}}{\sqrt{n_\alpha!}}|0, \dots, 0\rangle$ with eigenvalues $E_{n_1, \dots, n_N} = \sum_{\alpha=1}^N \hbar\omega_\alpha(n_\alpha + \frac{1}{2})$. Transforming back via $\hat{\boldsymbol{\eta}} = \mathbf{A}\hat{\boldsymbol{\zeta}}$ expresses physical displacement operators as linear superpositions of quantized normal-mode excitations:

$$\hat{\eta}_j = \sum_{\alpha=1}^{N} A_{j\alpha}\sqrt{\frac{\hbar}{2\omega_\alpha}}\left(\hat{a}_\alpha + \hat{a}_\alpha^\dagger\right)$$

---

## 5. Continuum Limit and Second-Quantized Scalar Phonon Field Theory

### 5.1 Discrete Harmonic Chain and Lattice Dispersion

Consider a one-dimensional chain of $N$ identical atoms of mass $m$, equilibrium spacing $a$, and total length $L = Na$, coupled by nearest-neighbor harmonic springs of stiffness $\kappa$ under periodic boundary conditions ($\eta_{j+N} = \eta_j$):

$$L_{\text{disc}} = \sum_{j=1}^{N} \left[ \frac{1}{2}m\dot{\eta}_j^2 - \frac{1}{2}\kappa(\eta_{j+1} - \eta_j)^2 \right] \implies m\ddot{\eta}_j = \kappa(\eta_{j+1} - 2\eta_j + \eta_{j-1})$$

Periodic boundary conditions restrict allowed wavevectors to the first Brillouin zone $k_n = \frac{2\pi n}{Na} = \frac{2\pi n}{L}$ ($n \in \{-\frac{N}{2}+1, \dots, \frac{N}{2}\}$). Substituting $\eta_j(t) = A_k e^{i(kja - \omega_k t)}$ yields the exact discrete acoustic dispersion relation:

$$-m\omega_k^2 = 2\kappa\left(\cos(ka) - 1\right) = -4\kappa\sin^2\left(\frac{ka}{2}\right) \implies \omega_k = 2\sqrt{\frac{\kappa}{m}}\left|\sin\left(\frac{ka}{2}\right)\right|$$

### 5.2 Continuum Limit ($a \to 0, N \to \infty$ with $L = Na$ Fixed)

Holding the linear mass density $\mu \equiv m/a$ and elastic modulus $Y \equiv \kappa a$ finite as $a \to 0$ and $N \to \infty$, we promote $x_j = ja \to x \in [0, L]$ and $\eta_j(t) \to \phi(x, t)$. Replacing $\frac{\eta_{j+1} - \eta_j}{a} \to \partial_x \phi(x, t)$ and $\sum_j a \to \int_0^L dx$ yields the continuum Lagrangian and Euler-Lagrange wave equation:

$$L = \int_{0}^{L} dx\,\mathcal{L}, \qquad \mathcal{L} = \frac{1}{2}\mu\left(\frac{\partial\phi}{\partial t}\right)^2 - \frac{1}{2}Y\left(\frac{\partial\phi}{\partial x}\right)^2$$

$$\mu\frac{\partial^2\phi}{\partial t^2} - Y\frac{\partial^2\phi}{\partial x^2} = 0 \iff \frac{\partial^2\phi}{\partial t^2} - v_s^2\frac{\partial^2\phi}{\partial x^2} = 0, \qquad v_s \equiv \sqrt{\frac{Y}{\mu}} = a\sqrt{\frac{\kappa}{m}}$$

In the continuum limit, the Brillouin zone boundaries $\pm\pi/a \to \pm\infty$, and the dispersion relation becomes strictly linear for all wavevectors $k = \frac{2\pi n}{L}$ ($n \in \mathbb{Z}$):

$$\omega_k = v_s |k|$$

Defining the canonical momentum density $\Pi(x, t) \equiv \frac{\partial \mathcal{L}}{\partial(\partial_t \phi)} = \mu\,\partial_t \phi(x, t)$, the continuum Hamiltonian is:

$$H = \int_{0}^{L} dx \left[ \frac{1}{2\mu}\Pi(x, t)^2 + \frac{1}{2}Y\left(\frac{\partial\phi(x, t)}{\partial x}\right)^2 \right]$$

### 5.3 Second-Quantized Phonon Field Operators and Diagonal Hamiltonian

Promoting $\phi$ and $\Pi$ to Hermitian field operators satisfying equal-time canonical commutation relations:

$$\left[\hat{\phi}(x, t), \hat{\Pi}(x', t)\right] = i\hbar\,\delta(x - x'), \qquad \left[\hat{\phi}(x, t), \hat{\phi}(x', t)\right] = 0, \qquad \left[\hat{\Pi}(x, t), \hat{\Pi}(x', t)\right] = 0$$

and separating the $k = 0$ rigid-translation zero mode ($[\hat{\Phi}_0, \hat{\Pi}_0] = i\hbar$) from the $k \neq 0$ oscillatory modes ($[\hat{a}_k, \hat{a}_{k'}^\dagger] = \delta_{k,k'}$), the Heisenberg-picture field expansions are:

$$\hat{\phi}(x, t) = \frac{1}{\sqrt{L}}\hat{\Phi}_0(t) + \sum_{k \neq 0} \sqrt{\frac{\hbar}{2\mu L \omega_k}} \left( \hat{a}_k e^{i(kx - \omega_k t)} + \hat{a}_k^\dagger e^{-i(kx - \omega_k t)} \right)$$

$$\hat{\Pi}(x, t) = \frac{1}{\sqrt{L}}\hat{\Pi}_0 - i \sum_{k \neq 0} \sqrt{\frac{\hbar\mu\omega_k}{2L}} \left( \hat{a}_k e^{i(kx - \omega_k t)} - \hat{a}_k^\dagger e^{-i(kx - \omega_k t)} \right)$$

Evaluating the equal-time commutator explicitly confirms exact consistency with the periodic Dirac delta function on $[0, L]$:

$$\left[\hat{\phi}(x, t), \hat{\Pi}(x', t)\right] = \frac{i\hbar}{L} + \frac{i\hbar}{2L}\sum_{k \neq 0}\left(e^{ik(x-x')} + e^{-ik(x-x')}\right) = \frac{i\hbar}{L}\sum_{n=-\infty}^{\infty} e^{i\frac{2\pi n}{L}(x-x')} = i\hbar\,\delta(x - x')$$

Substituting $\hat{\Pi}$ and $\partial_x\hat{\phi}$ into the Hamiltonian integral and applying spatial orthogonality $\int_0^L dx\,e^{i(k\pm k')x} = L\,\delta_{k,\mp k'}$ together with $Yk^2 = \mu\omega_k^2$ causes the time-dependent pair terms ($\hat{a}_k\hat{a}_{-k}$ and $\hat{a}_k^\dagger\hat{a}_{-k}^\dagger$) to cancel identically. Identifying total mass $M = \mu L$ and center-of-mass momentum $\hat{P}_{\text{CM}} = \sqrt{L}\,\hat{\Pi}_0$ yields the diagonal second-quantized phonon Hamiltonian:

$$\hat{H} = \frac{\hat{P}_{\text{CM}}^2}{2M} + \sum_{k \neq 0} \hbar\omega_k\left(\hat{a}_k^\dagger\hat{a}_k + \frac{1}{2}\right), \qquad \omega_k = v_s |k|$$

---

## 6. Statistical Mechanics of the Phonon Gas and Debye Heat Capacity

### 6.1 Canonical Ensemble and Bose-Einstein Distribution

In the thermodynamic limit ($N \to \infty$), neglecting the $\mathcal{O}(1/N)$ center-of-mass translation term, the phonon gas Hamiltonian across spatial dimension $d$ and acoustic polarization branches $s$ is:

$$\hat{H} = \sum_{\mathbf{k}, s} \hbar\omega_{\mathbf{k}, s}\left(\hat{a}_{\mathbf{k}, s}^\dagger\hat{a}_{\mathbf{k}, s} + \frac{1}{2}\right)$$

At absolute temperature $T$ ($\beta \equiv \frac{1}{k_B T}$), each mode $(\mathbf{k}, s)$ has single-mode partition function and thermal Bose-Einstein occupation number:

$$Z_{\mathbf{k}, s} = \sum_{n=0}^{\infty} e^{-\beta\hbar\omega_{\mathbf{k}, s}(n + \frac{1}{2})} = \frac{e^{-\frac{1}{2}\beta\hbar\omega_{\mathbf{k}, s}}}{1 - e^{-\beta\hbar\omega_{\mathbf{k}, s}}} \implies \langle \hat{n}_{\mathbf{k}, s} \rangle = \frac{1}{e^{\hbar\omega_{\mathbf{k}, s}/(k_B T)} - 1}$$

Differentiating the thermal internal energy $U(T) = U_0 + \sum_{\mathbf{k}, s} \hbar\omega_{\mathbf{k}, s}\langle\hat{n}_{\mathbf{k}, s}\rangle$ with respect to $T$ at constant volume yields the exact heat capacity:

$$C_V(T) = \left(\frac{\partial U}{\partial T}\right)_V = k_B \sum_{\mathbf{k}, s} \left(\frac{\hbar\omega_{\mathbf{k}, s}}{k_B T}\right)^2 \frac{e^{\hbar\omega_{\mathbf{k}, s}/(k_B T)}}{\left(e^{\hbar\omega_{\mathbf{k}, s}/(k_B T)} - 1\right)^2}$$

### 6.2 One-Dimensional Debye Heat Capacity ($d = 1$)

For a 1D monatomic chain of $N$ atoms and length $L = Na$ with $1$ longitudinal acoustic branch ($\omega_k = v_s |k|$), replacing $\sum_k \to 2 \cdot \frac{L}{2\pi}\int_0^\infty dk$ gives the constant density of states $g_{1\text{D}}(\omega) = \frac{L}{\pi v_s}$. Enforcing the mode-conservation cutoff $\int_0^{\omega_D} g_{1\text{D}}(\omega)\,d\omega = N$ defines the 1D Debye frequency and Debye temperature:

$$\omega_D = \frac{\pi v_s N}{L} = \frac{\pi v_s}{a}, \qquad \Theta_D \equiv \frac{\hbar\omega_D}{k_B} = \frac{\pi\hbar v_s}{k_B a}, \qquad g_{1\text{D}}(\omega) = \frac{N}{\omega_D}$$

Changing variables to $x \equiv \frac{\hbar\omega}{k_B T}$ ($x_D = \frac{\Theta_D}{T}$):

$$C_V^{(1\text{D})}(T) = N k_B \left(\frac{T}{\Theta_D}\right) \int_{0}^{\Theta_D / T} \frac{x^2 e^x}{\left(e^x - 1\right)^2}\,dx$$

* **Low-Temperature Regime ($T \ll \Theta_D$):** Extending the upper limit to $\infty$ and integrating by parts gives $\int_0^\infty \frac{x^2 e^x}{(e^x - 1)^2}\,dx = 2\,\Gamma(2)\zeta(2) = \frac{\pi^2}{3}$, yielding a linear temperature dependence:
  $$C_V^{(1\text{D})}(T) \approx \frac{\pi^2}{3} N k_B \left(\frac{T}{\Theta_D}\right) = \frac{\pi k_B^2 L}{3\hbar v_s}\,T \qquad (T \ll \Theta_D)$$
* **High-Temperature Regime ($T \gg \Theta_D$):** Expanding $\frac{x^2 e^x}{(e^x - 1)^2} = 1 + \mathcal{O}(x^2)$ for $x \ll 1$ recovers the classical 1D Dulong-Petit limit:
  $$C_V^{(1\text{D})}(T) \approx N k_B \left(\frac{T}{\Theta_D}\right) \int_{0}^{\Theta_D / T} 1\,dx = N k_B \qquad (T \gg \Theta_D)$$

### 6.3 Three-Dimensional Debye Heat Capacity ($d = 3$)

For a 3D crystal of $N$ atoms in volume $V$ with $1$ longitudinal branch ($v_L$) and $2$ transverse branches ($v_T$), converting $\sum_{\mathbf{k}, s} \to \sum_{s=1}^3 \frac{V}{(2\pi)^3}\int_0^\infty 4\pi k^2\,dk$ gives the quadratic density of states:

$$g_{3\text{D}}(\omega) = \frac{V\omega^2}{2\pi^2}\left(\frac{1}{v_L^3} + \frac{2}{v_T^3}\right) \equiv \frac{3V\omega^2}{2\pi^2 \bar{v}_s^3}, \qquad \frac{3}{\bar{v}_s^3} \equiv \frac{1}{v_L^3} + \frac{2}{v_T^3}$$

Enforcing total mode conservation $\int_0^{\omega_D} g_{3\text{D}}(\omega)\,d\omega = 3N$ fixes the 3D Debye frequency and temperature:

$$\omega_D = \bar{v}_s\left(\frac{6\pi^2 N}{V}\right)^{1/3}, \qquad \Theta_D \equiv \frac{\hbar\omega_D}{k_B} = \frac{\hbar\bar{v}_s}{k_B}\left(\frac{6\pi^2 N}{V}\right)^{1/3}, \qquad g_{3\text{D}}(\omega) = \frac{9N}{\omega_D^3}\omega^2$$

Changing variables to $x = \frac{\hbar\omega}{k_B T}$ ($x_D = \frac{\Theta_D}{T}$):

$$C_V^{(3\text{D})}(T) = 9 N k_B \left(\frac{T}{\Theta_D}\right)^3 \int_{0}^{\Theta_D / T} \frac{x^4 e^x}{\left(e^x - 1\right)^2}\,dx$$

* **Low-Temperature Regime ($T \ll \Theta_D$):** Extending the upper limit to $\infty$ and integrating by parts gives $\int_0^\infty \frac{x^4 e^x}{(e^x - 1)^2}\,dx = 4\,\Gamma(4)\zeta(4) = \frac{4\pi^4}{15}$, yielding the **Debye $T^3$ law**:
  $$C_V^{(3\text{D})}(T) \approx \frac{12\pi^4}{5} N k_B \left(\frac{T}{\Theta_D}\right)^3 = \frac{2\pi^2 k_B^4 V}{5\hbar^3 \bar{v}_s^3}\,T^3 \qquad (T \ll \Theta_D)$$
* **High-Temperature Regime ($T \gg \Theta_D$):** Expanding $\frac{x^4 e^x}{(e^x - 1)^2} = x^2 + \mathcal{O}(x^4)$ for $x \ll 1$ recovers the classical 3D **Dulong-Petit law**:
  $$C_V^{(3\text{D})}(T) \approx 9 N k_B \left(\frac{T}{\Theta_D}\right)^3 \int_{0}^{\Theta_D / T} x^2\,dx = 3 N k_B \qquad (T \gg \Theta_D)$$

### 6.4 Comparative Summary of Asymptotic Thermodynamics

| Spatial Dimension ($d$) | Phonon Density of States $g(\omega)$ | Debye Temperature $\Theta_D$ | Low-Temperature Limit ($T \ll \Theta_D$) | High-Temperature Limit ($T \gg \Theta_D$) |
| :--- | :--- | :--- | :--- | :--- |
| **$d = 1$ (Linear Chain)** | $\dfrac{L}{\pi v_s} = \dfrac{N}{\omega_D}$ | $\dfrac{\pi \hbar v_s}{k_B a}$ | $\dfrac{\pi^2}{3} N k_B \left(\dfrac{T}{\Theta_D}\right) \propto T$ | $N k_B$ |
| **$d = 3$ (Bulk Crystal)** | $\dfrac{3V\omega^2}{2\pi^2 \bar{v}_s^3} = \dfrac{9N\omega^2}{\omega_D^3}$ | $\dfrac{\hbar \bar{v}_s}{k_B}\left(\dfrac{6\pi^2 N}{V}\right)^{1/3}$ | $\dfrac{12\pi^4}{5} N k_B \left(\dfrac{T}{\Theta_D}\right)^3 \propto T^3$ | $3 N k_B$ |