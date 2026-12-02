---
file_format: mystnb
kernelspec:
  name: python3
---
# GIST: GENE & GX

:::{admonition} Experimental Feature
:class: caution
This feature is experimental and still being tested.
:::

:::{versionadded} 1.3
:::

This is the interface to the gyrokinetic turbulence code *GENE* using *GIST*-files.
It can be used to generate GIST-files for specified fieldlines from a GVEC equilibrium.

The interface is installed automatically with pyGVEC and available with `pygvec to-gist`.

## Usage

`pygvec to-gist` is a pyGVEC subcommand which is installed as part of the `gvec` package.

The options for `pygvec to-gist` are:
```{code-cell} ipython3
:tags: [remove_input]
!pygvec to-gist --help
```

A typical conversion command would then be:
```bash
pygvec to-gist gene -s 0.25 -p -v
```
which will look for a GVEC parameter- and statefile in the current directory.

## Derivations for GIST quantities

### Boozer coordinates

Boozer coordinates $\left(\rho,\theta_B,\zeta_B\right)$ are a particular kind of straight-fieldline coordinates, where the following relations hold for the magnetic field $\vec{B}$:

$$
\begin{align}
\vec{B}\cdot\nabla\rho_B = B^{\rho_B} &= 0 \\
\vec{B}\cdot\nabla\theta_B = B^{\theta_B} &= \frac{1}{\Jac_{B}}\frac{d\Phi}{d\rho}\iota \\
\vec{B}\cdot\nabla\zeta_B = B^{\zeta_B} &= \frac{1}{\Jac_{B}}\frac{d\Phi}{d\rho} \\
\vec{B}\cdot\vec{e}_{\theta_B} = B_{\theta_B}(\rho_B) \\
\vec{B}\cdot\vec{e}_{\zeta_B} = B_{\zeta_B}(\rho_B) \\
\end{align}
$$

Here $\rho_B\in[0,1]$ is a radial, radius-like coordinate, typically chosen such that $\rho^2$ is the normalized toroidal flux.
$\theta_B, \zeta_B \in [0,2\pi)$ are the poloidal and toroidal periodic, angle-like coordinates.

### changing coordinate directions

In GVEC, Boozer coordinates are right-handed and follow the directions of the logical (flux aligned) coordinates $\left(\rho,\theta,\zeta\right)$.
The directions of the two angular coordinates are arbitrary and need to be flipped in certain cases.

Flipping toroidally $\zeta \to -\zeta$ changes $\Phi \to -\Phi, \iota \to -\iota, \Jac \to -\Jac$.

Flipping poloidally $\theta \to -\theta$ changes $\chi \to -\chi, \iota \to -\iota, \Jac \to -\Jac$.

The geometry also needs to be flipped accordingly and all derived quantities change, but the formulas stay the same.

### Fieldline coordinates

The transformation to the fieldline coordinates $\left(\rho_\alpha,\alpha,\phi_\alpha\right)$ can be defined as:

$$
\begin{align}
\rho_\alpha &= \rho_B \\
\alpha &= \theta_B / \iota - \zeta_B \\
\phi_\alpha &= \theta_B
\end{align}
$$

$$
\begin{align}
\pdv{\rho_\alpha}{\rho_B} &= 1 &
\pdv{\rho_\alpha}{\theta_B} &= 0 &
\pdv{\rho_\alpha}{\zeta_B} &= 0 \\
\pdv{\alpha}{\rho_B} &= -\frac{\theta_B}{\iota^2} \frac{d\iota}{d\rho} &
\pdv{\alpha}{\theta_B} &= \frac{1}{\iota} &
\pdv{\alpha}{\zeta_B} &= -1 \\
\pdv{\phi_\alpha}{\rho_B} &= 0 &
\pdv{\phi_\alpha}{\theta_B} &= 1 &
\pdv{\phi_\alpha}{\zeta_B} &= 0 \\
\end{align}
$$

The inverse transformation is then:

$$
\begin{align}
\rho_B &= \rho_\alpha \\
\theta_B &= \phi_\alpha \\
\zeta_B &= \phi_\alpha / \iota - \alpha
\end{align}
$$

$$
\begin{align}
\pdv{\rho_B}{\rho_\alpha} &= 1 &
\pdv{\rho_B}{\alpha} &= 0 &
\pdv{\rho_B}{\phi_\alpha} &= 0 \\
\pdv{\theta_B}{\rho_\alpha} &= 0 &
\pdv{\theta_B}{\alpha} &= 0 &
\pdv{\theta_B}{\phi_\alpha} &= 1 \\
\pdv{\zeta_B}{\rho_\alpha} &= -\frac{\phi_\alpha}{\iota^2} \frac{d\iota}{d\rho} &
\pdv{\zeta_B}{\alpha} &= -1 &
\pdv{\zeta_B}{\phi_\alpha} &= \frac{1}{\iota} \\
\end{align}
$$

The reciprocal and tangential basis vectors are then:

$$
\begin{align}
\nabla\rho_\alpha &= \nabla\rho_B \\
\nabla\alpha &= -\frac{\theta_B}{\iota^2} \frac{d\iota}{d\rho} \nabla\rho_B + \frac{1}{\iota} \nabla\theta_B - \nabla\zeta_B \\
\nabla\phi_\alpha &= \nabla\theta_B
\end{align}
$$

$$
\begin{align}
\vec{e}_{\rho_\alpha} &= \vec{e}_{\rho_B} -\frac{\phi_\alpha}{\iota^2} \frac{d\iota}{d\rho} \vec{e}_{\zeta_B} \\
\vec{e}_{\alpha} &= -\vec{e}_{\zeta_B} \\
\vec{e}_{\phi_\alpha} &= \vec{e}_{\theta_B} + \frac{1}{\iota} \vec{e}_{\zeta_B}
\end{align}
$$

And the Jacobian determinant is

$$
\begin{align}
\Jac_\alpha &= \vec{e}_{\rho_\alpha} \cdot \vec{e}_\alpha \times \vec{e}_{\phi_\alpha} \\
&= \left(\vec{e}_{\rho_B} -\frac{\phi_\alpha}{\iota^2} \frac{d\iota}{d\rho} \vec{e}_{\zeta_B}\right)
\cdot \left(-\vec{e}_{\zeta_B}\right)
\times \left( \vec{e}_{\theta_B} + \frac{1}{\iota} \vec{e}_{\zeta_B} \right) \\
&= \Jac_B.
\end{align}
$$

The magnetic field takes the form

$$
\begin{align}
\vec{B} &= B^{\theta_B} \vec{e}_{\theta_B} + B^{\zeta_B} \vec{e}_{\zeta_B} \\
&= \frac{1}{\Jac_{B}} \frac{d\Phi}{d\rho} \left( \iota\vec{e}_{\theta_B} + \vec{e}_{\zeta_B} \right) \\
&= \frac{\iota}{\Jac_{B}} \frac{d\Phi}{d\rho} \vec{e}_{\phi_\alpha} \\
B^{\rho_\alpha} &= 0 \\
B^{\alpha} &= 0 \\
B^{\phi_\alpha} &= \frac{\iota}{\Jac_{B}} \frac{d\Phi}{d\rho} = \frac{1}{\Jac_B} \frac{d\chi}{d\rho}, \\
\end{align}
$$

which shows that the magnetic field is tangential to the fieldline defined by constant $\rho,\alpha$.

The derivatives of some quantity $Q$ in fieldline coordinates are then:

$$
\begin{align}
\pdv{Q}{\rho_\alpha} &= \pdv{Q}{\rho_B} -\frac{\phi_\alpha}{\iota^2} \frac{d\iota}{d\rho} \pdv{Q}{\zeta_B} \\
\pdv{Q}{\alpha} &= -\pdv{Q}{\zeta_B} \\
\pdv{Q}{\phi_\alpha} &= \pdv{Q}{\theta_B} + \frac{1}{\iota} \pdv{Q}{\zeta_B}
\end{align}
$$

### GIST quantities

The GIST coordinate system is defined as

$$\left(x^1,x^2,x^3\right) = \left(\rho, \rho_0 \iota_0 \alpha, \phi_\alpha\right),$$

where

$$\iota_0 = \iota(\rho_0)$$

and $\rho_0$ is the position of the flux surface of interest.

The normalized GIST coordinate system is defined as

$$\left(\hat{x}^1,\hat{x}^2,\hat{x}^3\right) = \left(ax^1, ax^2, ax^3\right).$$

The reciprocal basis vectors in the normalized GIST coordinate system are then

$$
\begin{align}
\nabla\hat{x}^1 &= \hat\nabla x^1 = a \nabla\rho \\
\nabla\hat{x}^2 &= \hat\nabla x^2 = a \rho_0\iota_0 \nabla\alpha \\
\nabla\hat{x}^3 &= \hat\nabla x^3 = a \nabla\phi_\alpha,
\end{align}
$$

with the normalized gradient $\hat\nabla = a\nabla$.
The associated components of the metric tensor, defined as

$$g^{ij} = \nabla i \cdot \nabla j$$

are

$$
\begin{align}
\hat{g}^{11} &= a^2 g^{\rho\rho} &
\hat{g}^{12} &= a^2 \rho_0 \iota_0 g^{\rho\alpha} \\
& &
\hat{g}^{22} &= a^2 \rho_0^2 \iota_0^2 g^{\alpha\alpha}.
\end{align}
$$

The Jacobian determinant is

$$\hat\Jac = \frac{\Jac_\alpha}{\rho_0\iota_0 a^3}$$

and the magnetic field is defined by:

$$
\begin{align}
\vec{B} &:= B_\text{ref} \hat\nabla x^1 \times \hat\nabla x^2 \\
&= B_\text{ref} a^2\rho_0\iota_0 \nabla\rho \times \nabla\alpha \\
&= B_\text{ref} \frac{a^2\rho_0\iota_0}{\Jac_\alpha} \vec{e}_{\phi_\alpha} \\
\vec{B} &= \frac{\iota}{\Jac_{B}} \frac{d\Phi}{d\rho} \vec{e}_{\phi_\alpha} \\
B_\text{ref} &= \frac{d\Phi}{d\rho} \frac{1}{a^2\rho_0} \\
\end{align}
$$

Note that with the usual convention of $\Phi = \Phi_\text{edge}\rho^2$, it follows

$$\frac{d\Phi}{d\rho} = 2\rho\Phi_\text{edge} \quad\Rightarrow\quad B_\text{ref} = \frac{2\Phi_\text{edge}}{a^2}.$$

Some quantities of interest are (see relevant literature on GENE for definitions and motivation):

$$
\begin{align}
L_1 &= - \frac{1}{B_\text{ref}\iota_0\rho_0} \left[ \pdv{\modB}{\alpha}
+ \frac{g^{\rho\rho}g^{\alpha\phi}-g^{\rho\alpha}g^{\rho\phi}}{g^{\rho\rho}g^{\alpha\alpha}-g^{\rho\alpha}g^{\rho\alpha}}
\pdv{\modB}{\phi_\alpha} \right] \\
L_2 &= \frac{1}{B_\text{ref}} \left[ \pdv{\modB}{\rho_\alpha}
+ \frac{g^{\alpha\alpha}g^{\rho\phi}-g^{\rho\alpha}g^{\alpha\phi}}{g^{\rho\rho}g^{\alpha\alpha}-g^{\rho\alpha}g^{\rho\alpha}}
\pdv{\modB}{\phi_\alpha} \right] \\
\hat{b} &= \frac{\modB}{B_\text{ref}} \\
\hat{b}_\phi &= \frac{1}{B_\text{ref}} \pdv{\modB}{\phi_\alpha} \\
q_0 &= \frac{1}{\iota_0} \\
\hat{s} &= \rho_0\iota_0 \frac{d\iota}{d\rho} \\
\hat{\beta} &= \frac{p_0 \mu_0}{B_\text{ref}^2} \\
\hat{p} &= -\frac{a^4 \mu_0}{2 \Phi_\text{edge} |\Phi_\text{edge}|} \frac{dp}{d\rho} \\
\end{align}
$$

For comparison with VMEC quantities, note that

$$
\pdv{Q}{\rho} = \frac{ds}{d\rho} \pdv{Q}{s} = 2\rho \pdv{Q}{s}.
$$

### coordinate directions

In principle the directions of $\theta_B,\zeta_B$ are arbitrary.
It can however make sense to fix their directions such that certain quantities become positive.

Let us note:

$$
\begin{align}
B_\text{ref} &= \frac{d\Phi}{d\rho} \frac{1}{a^2\rho_0} \\
\hat\Jac &= \frac{\Jac_B}{\rho_0\iota_0 a^3} \\
\iota &= \frac{d\chi}{d\Phi} \\
\end{align}
$$

In order for $B_\text{ref}$ to be positive, we need to choose the direction of $\zeta_B$, such that the toroidal magnetic flux $\Phi$ is positive.

Any change in direction also changes the sign of $\iota$ and $\Jac_B$.
$\hat\Jac$ however maintains the sign.

We can therefore change the direction of $\theta_B$, such that the poloidal magnetic flux $\chi$ is also positive.

### definition of major & minor radius

GIST uses the major and minor radius, which are not uniquely defined.
GVEC per default uses [a geometric, frame independent definition](/dev/derivations.md#effective-geometric-quantities), selectable with `--radius=geometric`:

$$
\begin{align}
r_\text{major} &= \frac{L_\text{axis}}{2\pi} \\
r_\text{minor} &= \sqrt{\frac{V}{\pi L_\text{axis}}}
\end{align}
$$

An alternative definition, intended for comparison with VMEC is available with `--radius=cylindrical` (or `--radius=VMEC-like`):

$$
\begin{align}
A &= \frac{1}{2\pi} \int \frac{1}{R} \dd{V} \\
r_\text{minor} &= \sqrt{\frac{A}{\pi}} \\
r_\text{major} &= \frac{V}{2\pi A},
\end{align}
$$

where $A$ is the average area of the $RZ$ cross-section.

Another alternative is available with `--radius=cross-section`:

$$
\begin{align}
A &= \frac{\langle \Jac_l \rangle}{2\pi} \\
r_\text{minor} &= \sqrt{\frac{A}{\pi}} \\
r_\text{major} &= \frac{V}{2\pi A},
\end{align}
$$

where $\Jac_l$ is the logical (or poloidal) Jacobian determinant and $A$ is the average area of the cross-section.
Note that this depends on the definition of the cross-sections (i.e. the *frame*)!
This means the exact same geometry, represented in different coordinates, would yield a different major and minor radius!
This definition is equal to `--radius=cylindrical` only in the case of cylindrical coordinates.

## GIST for GENE

The GIST format for GENE contains the Fortran namelist `parameters` with:
* `s0` $= \rho_0^2$
* `my_dpdx` $= \hat{p}$
* `q0` $= q_0$
* `shat` $= \hat{s}$
* `gridpoints`
* `n_pol` $= n_\text{pol}$
* `Lref` $= a$
* `Bref` $= B_\text{ref}$
* `n0_global` $= N_{FP}$
* `beta` $= \hat{\beta}$

followed by whitespace separated columns of
1) $\hat{g}^{11}$
2) $\hat{g}^{12}$
3) $\hat{g}^{22}$
4) $\hat{b}$
5) $\hat\Jac$
6) $L_2$
7) $-L_1$
8) $\hat{b}_\phi$

which are evaluated at `gridpoints` equidistantly spaced points in $\phi_\alpha\in\left[-n_\text{pol}\pi,n_\text{pol}\pi\right)$ for a fixed $\rho=\rho_0$ and $\alpha$.

## GIST for GX
:::{versionadded} 1.6
:::

The GIST format for GX starts with a table of whitespace separated values for the fieldline data, followed by key value pairs.

The fieldline data consists of nine columns, with each row corresponding to a point along the fieldline. The columns are as follows:
1. `theta/npol`
2. `bmag` $= |\hat{B}|$
3. `grho` $= \sqrt{g^{11}}$
4. `gds2` $= g^{22}$
5. `gds21` $= -\sigma\hat{s}g^{12}$
6. `gds22` $= \hat{s}^2 g^{11}$
7. `gbdrift` $= -2\sigma \frac{L_2}{|\hat{B}|}$
8. `gbdrift0` $= 2 \hat{s} \frac{L_1}{|\hat{B}|}$
9. `cvdrift` $= -2\sigma \frac{L_2}{|\hat{B}|} + \frac{\text{dpdx}}{\hat{B}^2}$

where

$$
\begin{align}
\hat{B} &= \frac{B}{B_a} \\
B_a &= 2 \frac{\Phi_\text{edge}}{a^2} \\
\sigma &= \operatorname{sgn}\left({\Phi_\text{edge}}\right) = \frac{\Phi_\text{edge}}{|\Phi_\text{edge}|} \\
\text{dpdx} &= -\frac{\mu_0 \rho a^4 \pdv{p}{s}}{\Phi_\text{edge}^2}
= -\frac{\mu_0 a^4 \pdv{p}{\rho}}{2 \Phi_\text{edge}^2}.
\end{align}
$$

The value `cvdrift0 = gbdrift0` is unused.

There are `gridpoints` rows of points, which are equidistantly spaced in the boozer poloidal angle from $-\pi n_\text{pol}$ to $\pi n_\text{pol}$ **including the endpoints**. `gridpoints` should be chosen to be odd.

The key-value pairs follow the format
```
key = value
```
where `value` is an integer or floating-point number (in decimal representation).
The key-value pairs are:

1. `ntheta`: number of points in the parallel direction (should be an odd number)
2. `npol`: number of poloidal turns
3. `desired_normalized_toroidal_flux`: coordinate $s$
4. `q`: safety factor defined as $q = \frac{1}{\iota}$
5. `shat`: shear - same as for GENE
6. `alpha`: fieldline label - same as for GENE
7. `Rmaj`: major radius
8. `nfp`: number of field periods
9. `zeta_center`: defined as $\alpha q$
10. `drhodpsi`: defined as $\frac{1}{2 \rho |\Phi_\text{edge}|}$
11. `gradpar`: defined as $\langle \frac{1}{|\Jac| \hat{B}^2}\rangle$

where $\langle\cdot\rangle$ denotes the average along the flux tube (to smooth out errors).
