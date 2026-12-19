# A bounded mountain pass for a neutral Coulomb molecule

## Theorem and plan of proof

Consider the Born–Oppenheimer energy for \(M\) point nuclei of charges \(Z_j\in\{1,2,\ldots\}\) and \(N=\sum_j Z_j\) electrons in three dimensions, with the full fermionic spin space. For **any** two finite collision-free configurations \(R^0,R^1\), put
\[
 c=\inf_{R:[0,1]\to\mathcal Q,\ R(0)=R^0,\ R(1)=R^1}\ 
                         \max_{s\in[0,1]} E(R(s)),
\]
where the paths are continuous and \(\mathcal Q\) is the collision-free configuration space. Then there is a continuous path in \(\mathcal Q\) with these endpoints and maximum \(c\). In particular the constant sequence of this path answers PC-587 affirmatively. There is no assumption that the barrier is strict or that the ground states are simple.

The model is that of [Lewin, §2, equations (1)–(2) and Open Problem 3](https://comptes-rendus.academie-sciences.fr/physique/articles/10.5802/crphys.249/) and [Anapolitanos and Lewin, §1.1](https://arxiv.org/pdf/1809.06110). We use units with electron kinetic energy \(-\Delta\). Starting with \(-\frac12\Delta\), dilation of all positions by a common factor and rescaling all energies by a positive constant give this convention. For \(m\) electrons and any group of nuclei use the bottom of
\[
 H_m=\sum_{i=1}^m\left(-\Delta_i-\sum_j Z_j|x_i-R_j|^{-1}\right)
       +\sum_{i<l}|x_i-x_l|^{-1}
       +\sum_{j<k} Z_j Z_k |R_j-R_k|^{-1}
\]
on the antisymmetric space with two spin states per electron. At zero electrons only the last sum remains. All sublevel sets concern energies minimized over the electrons. The paths need not carry a continuous choice of electronic eigenvectors.

**Proof structure.** We compactify by remembering all bounded relative displacements, including internal configurations of fragments that recede from one another. The central issue is whether several path components of a finite sublevel can meet at one point added in this compactification. The following parts prove they cannot.

1. Part I sets up the compact space and local path components.
2. Part II moves a single fragment of an actual finite configuration, at fixed internal shapes, to a prescribed large contact radius. The estimate is uniform near the limiting shapes.
3. Parts III–V analyze two *fixed* limiting shapes. Part III gives a finite matrix expansion valid through degeneracies. Part IV proves connectedness and eigenvalue estimates for its angular terms. Part V combines translation comparison with a heat equation on the two rotation groups to exclude further components escaping to infinity.
4. Part VI joins the possible contacts, allowing arbitrary ties between allocations of the electrons. Part VII proves local constancy by induction on the number of separated groups and obtains the path.

The order of limits is essential. We take the limit of moving shapes **after** descending to a fixed contact radius. This uses the fixed-shape theorem only at actual limiting shapes and requires no uniform expansion through changes of their spectral multiplicities. Numbering within each part is local.

## Part I. Compact space of configurations

### Finite sublevels

Take labelled configurations modulo translation by putting the first nucleus at the origin. Fix representatives of the endpoints. The general position space is path connected by moving nuclei along paths avoiding the finitely many others, using distinct temporary positions disjoint from the endpoint positions if necessary. A finite path has a compact image, so \(c\) is finite once continuity is established. Subtracting a moving first nucleus and adding back a translation interpolating the prescribed endpoint translations preserve all energies and separations. Overall proper rotations are connected symmetries and can also be appended at constant energy. The theorem applies to any prescribed representatives.

#### Spectral inputs and their scope

We record the numbered sources, then verify the threshold and binding arguments for our precise spin convention. In this paragraph the nuclei are fixed and distinct, \(Z=\sum_j Z_j>0\), and \(E_m=\inf\sigma(H_m)\). The scalar nuclear repulsion shifts every energy and every threshold by the same amount.

* **HVZ.** [M. Lewin, *Geometric methods for nonlinear many-body quantum systems*, Theorem 2.1, (2.13), and Remark 2.6](https://arxiv.org/pdf/1009.2836v3), for the Hamiltonian (2.6) with kinetic energy \(-\Delta/2\), gives \(\inf\sigma_{\rm ess}(H_m)=E_{m-1}\) for \(m\ge1\). In that statement the particles are bosons or fermions on \(\mathbb R^D\), the real one-body and pair potentials are finite sums of functions in \(L^p\) with \(\max(1,D/2)<p<∞\) or bounded functions tending to zero at infinity, and the pair potential is even and nonnegative. The free cluster bottoms are zero. The remark covers internal degrees of freedom. Here \(D=3\), the near parts of the Coulomb kernels are square integrable and the far parts bounded and vanishing at infinity. One may apply the kinetic normalization to \(H_m/2\) with the potentials also halved. This threshold assertion is used even for negative ions.
* **Zhislin.** For \(1\le m\le Z\) the fixed-nuclei electronic Coulomb Hamiltonian has discrete spectrum below its essential threshold. In particular \(E_m<E_{m-1}\), so the bottom is isolated with finite multiplicity. See [É. Cancès, *Introduction to First-Principle Simulation of Molecular Systems*, Theorem 26, p. 86](https://link.springer.com/chapter/10.1007/978-3-319-49631-3_2), which gives, for the neutral or positively charged molecule with kinetic term \(-\Delta/2\) and no nuclear constant, a sequence of discrete eigenvalues tending to the threshold from below and essential spectrum equal to the upper half-line starting there. We use only strict binding. For the kinetic normalization, if lengths in that convention are \(x/2\) and \(R/2\), dividing its Hamiltonian by two gives ours. We never infer strict binding for \(m>Z\) from this theorem.

For the operator facts we use [G. Teschl, *Mathematical Methods in Quantum Mechanics*, Lemma 2.3, Theorems 3.7–3.8 and 4.14, (6.27)–(6.28)](https://www.mat.univie.ac.at/~gerald/ftp/book-schroe/schroe.pdf). A symmetric operator \(A\) is self-adjoint if \(A+z\) and \(A+\bar z\) are both onto for some complex \(z\). A self-adjoint \(A\) has a unique projection-valued resolution \(A=\int\lambda\,dP_A(\lambda)\). A real point is spectral exactly when every open interval about it has nonzero projection, and essential exactly when every such projection has infinite rank. Thus for a bounded-below operator the spectral bottom is the infimum of the form on unit vectors, and the essential threshold is the infimum of levels below which the spectral projection has infinite rank (use compactness of bounded closed spectral intervals). For self-adjoint operators on separate tensor factors the self-adjoint realization of a real polynomial in them has spectrum the closure of the polynomial image of the product spectra. Part III uses the sum, for which a gap follows also by summing the two ground-projection bounds.

For clarity, the operator domain is the antisymmetric Sobolev space of order two. In three dimensions \(\|u/|x|\|_2\le2\|\nabla u\|_2\) follows by integrating \(\operatorname{div}(x/|x|^2)=|x|^{-2}\) against \(|u|^2\) and using Cauchy–Schwarz, first on smooth compactly supported functions and then by density. Translation and integration in the other coordinates suffice for every electron kernel. Thus the potentials have arbitrarily small operator bound relative to the free kinetic operator \(T\), by \(\|\nabla u\|_2^2=\langle u,Tu\rangle\), and arbitrarily small relative form bound. In particular \(\|(H_m-T)(T\pm iL)^{-1}\|<1\) for large \(L\). The two Neumann inverses give self-adjointness on the stated domain and the form bound gives lower boundedness.

Here is a direct threshold check for \(m\ge1\). Approximate \(E_{m-1}\) by smooth compactly supported states and antisymmetrize with one normalized diffuse orbital in a distant annulus of radii \(R,2R\), with a fixed spin. For each fixed core trial the extra kinetic energy is \(O(R^{-2})\) by dilation and its interactions are \(O(R^{-1})\). The different choices of outer electron have disjoint supports. Infinitely many disjoint annuli also give mutually orthogonal trials with zero cross forms and energies at most \(E_{m-1}+\epsilon\), for arbitrary \(\epsilon>0\). By the spectral theorem the spectral subspace below \(E_{m-1}+2\epsilon\) must be infinite dimensional. This proves the upper threshold bound and \(E_m\le E_{m-1}\).

For the converse use a smooth square partition \(\eta_0^2+\sum_{i=1}^m\eta_i^2=1\) with \(\eta_0\) supported where every \(|x_i|\le2R\), and \(\eta_i\) supported where \(|x_i|\ge R\) and symmetric in the remaining variables. For example take raw weights \(\prod_j(1-a_j),a_1,\ldots,a_m\), where \(a_i\) is a smooth radial step from zero to one between \(R\) and \(2R\), and normalize by their Euclidean length, bounded below by a positive constant for fixed \(m\). Gradients are \(O(R^{-1})\). If a spectral subspace below \(E_{m-1}-\epsilon\) were infinite dimensional, an orthonormal sequence there would be bounded in \(H^1\) by the form estimate and weakly null in the Hilbert space. Its \(\eta_0\) part tends to zero in norm for fixed \(R\). Indeed after a smooth cutoff inside a larger cube the Fourier series on that cube has uniformly small squared tail \(O(K^{-2})\) beyond frequency \(K\), while every fixed coefficient tends to zero. This also proves the local compactness used in Part II by subselection of the coefficients. On each \(\eta_i\) piece with \(i>0\), keep the remaining \(m-1\) electrons, drop the outer kinetic energy and repulsions, and bound the lost attractions by \(C/R\) per unit mass. Summing gives a lower limit at least \(E_{m-1}-C/R-O(R^{-2})\), since the inner piece has a uniform lower form bound per unit mass and the localization cost is \(\sum_i|\nabla\eta_i|^2\) by expansion of squares. Sending \(R\) to infinity gives the contradiction.

Finally prove binding inductively for \(m-1<Z\). Use a normalized \((m-1)\)-electron ground state, available by the preceding strict step and the threshold result, starting with the empty core. Cut off every core electron inside \(R/2\) with product multiplier \(\chi\) equal to one up to \(R/4\). The squared norm tends to one and, choosing a fixed smooth profile scaled by the radius, the excess form is \(\int|\nabla\chi|^2|\Psi|^2=O(R^{-2})\) by testing the eigenvalue equation with \(\chi^2\Psi\). Use a smooth radial outer orbital \(R^{-3/2}\phi(x/R)\) with \(\phi\) normalized and supported in \(1<|x|<2\). All nuclei and core particles are inside its inner radius. For \(|a|<r\), averaging \(|r\omega-a|^{-1}\) gives \(1/r\), by integrating \((r^2+|a|^2-2r|a|u)^{-1/2}\,du/2\) from \(-1\) to \(1\). Thus after normalization and antisymmetrization the energy excess over \(E_{m-1}\) is
\[
 -(Z-m+1)R^{-1}\int |\phi(x)|^2|x|^{-1}\,dx+O(R^{-2})<0
\]
for large \(R\). This proves precisely the binding used here, including the spin multiplicities.

#### Analytic coordinates and finite labels

[W. Hunziker, *Distortion analyticity and molecular resonance curves*, Theorem 1, (19)–(20), p. 343](https://www.numdam.org/item/AIHPA_1986__45_4_339_0.pdf#page=6) states that at fixed pairwise distinct nuclear positions \(X\) the electronic molecular Coulomb operator at \(X+h\), for small real displacements, is unitarily equivalent to a type A analytic family for small complex \(h\). This means closed operators on a common domain, analytic on every domain vector. The result concerns the conjugated operators and does not require an isolated or simple eigenvalue. The same one-electron map on all coordinates commutes with permutations and acts trivially on spin. The nuclear constant is analytic locally. We detail the estimates also needed for the moving cutoff of Part II.

At any finite collision-free configuration the bottom is continuous for every electron count. We detail the stronger local description needed at the neutral count. Use smooth bumps in disjoint balls about the nuclei, one near its own nucleus. Under small displacements \(h_j\) of the nuclei, pull each electron back by the same change of variables \(x\mapsto x+\sum_j h_j\chi_j(x)\), including the unitary Jacobian factor. This respects spin and antisymmetry. The pulled-back Hamiltonian is real analytic as an operator from the common domain with its Sobolev norm to the Hilbert space. Indeed the kinetic coefficients follow from uniformly convergent inverse Jacobian and determinant series with bounded spatial derivatives through order two. A relative vector \(v\) of two particles changes to \(v+w\) with \(|w|\le C |h| |v|\), since the map also moves the nuclei correctly. The binomial series for the inverse square root of the squared length, with bilinear extension to complex parameters, converges absolutely with bound \(C/|v|\) on a small complex ball. Hardy's bound gives the claimed operator analyticity. The corresponding forms vary by at most \(C|h|\) times the kinetic form plus squared norm, as follows from the same changes before integration by parts. The uniform infinitesimal form bounds and the variational principle therefore give continuity, including at a nonisolated bottom.

At a neutral configuration of energy exactly \(c\), enclose the isolated bottom by a small circle in the resolvent set, containing no other spectral point. A resolvent Neumann series gives a real analytic finite-rank spectral projection of constant rank nearby, still containing the bottom by continuity. Project an initial basis and orthonormalize by the positive inverse square root of its Gram matrix. In this analytic basis the restriction is a finite Hermitian matrix. Its lowest eigenvalue is at most \(c\) exactly when the shifted matrix is not positive definite, a finite Boolean test of signs of analytic principal minors. Elsewhere strict separation from \(c\) is local by continuity. Thus the finite sublevel is locally semianalytic.

For the precise topological input use the Łojasiewicz–Hironaka triangulation theorem in [J.-P. Brasselet and M. J. Pflaum, *On the homology of algebras of Whitney functions over subanalytic sets*, §7.3 and Theorem 7.4, p. 35](https://annals.math.princeton.edu/wp-content/uploads/annals-v167-n1-p01.pdf#page=35). For a finite family of bounded subanalytic subsets of Euclidean space there is a compact parallelotope containing them in its interior with a finite subanalytic triangulation compatible with all of them. Under the triangulating homeomorphism each set is a union of images of relatively open simplices. Apply this to the sublevel intersected with a closed box about the point, contained in the collision-free chart where the finite analytic tests hold. This intersection is compact semianalytic in the ambient Euclidean space, hence subanalytic by the identity projection. Its preimage is closed, so it contains every face of each simplex it contains and is a finite subcomplex. At any point of this polyhedron every sufficiently small relative ball is star-shaped about the point, since the finitely many closed simplices missing it have positive distance from it. Transport these neighborhoods back, staying inside the box interior at the original point. This proves local path connectedness also at equality and at multiple eigenvalues. The path-component label is therefore locally constant. The same argument applies to the compact semialgebraic sublevels of the frame space in Part IV §2, where compactness also makes the number of open components finite.

If paths themselves are interpreted in the rigid-motion quotient, the same conclusion follows. In a finite energy sublevel, the union of path components in the orbit of any one component under rigid motions is invariant and both open and closed, since every path component is open. It descends to a clopen subset of the corresponding quotient sublevel (the orbit projection is open, including on invariant subspaces). A quotient path at this level therefore joins components in a single orbit. The connected part of the group preserves each component by paths, so for a fixed first endpoint one can reach some choice of the second endpoint from finitely many representatives, one per component of the group. Conversely those paths all project. Thus the quotient minimax is the minimum of finitely many labelled minimax values, each attained by the theorem below. This also allows a finite permutation group of identical nuclei. The main proof uses the fixed endpoints in the question.

### Displacement compactification and cluster continuity

Embed the centered configurations by \((R_i-R_j)_{i<j}\) in the finite product of the one-point compactifications \(\mathbb R^3\cup\{∞\}\). Its closure is compact metrizable. At a limit, finite relative displacement is an equivalence relation on indices, with the diagonal and reversed vectors understood. This follows by vector addition for convergent finite vectors. Each class has an ordinary finite configuration modulo translation, possibly with coincidences, and all cross-class vectors are infinite. Conversely every such tuple arises by translating the classes mutually apart (and approximating coincidences if necessary). Call the classes groups. This topology remembers every internal vector, but discards all directions and ratios of divergent separations.

Extend the energy at a point with groups \(I\) by
\[
 \bar E=\min_{\sum m_I=N}\sum_I E_I(m_I)
\]
where the arguments are the given internal configurations. At a collision put \(\bar E=+∞\). For finite total counts the electronic contribution is uniformly bounded below independently of the positions, by the translated Hardy bounds and dropping electron repulsion. Hence a collision forces energy to diverge.

Here is the cluster limit assertion for every fixed electron count. Suppose internal configurations converge to finite collision-free shapes while center distances diverge. The energy tends to the minimum sum just defined with that count. For the upper bound choose compactly supported smooth normalized approximations to the individual spectral bottoms for a minimizing allocation. Translate to the actual centers, take the product and normalize after antisymmetrizing. Different assignments have disjoint supports. The internal expectations converge by form continuity and all cross interactions vanish. Let the trial errors tend to zero.

For the lower bound let \(d\) be the smallest center separation. Take a smooth quadratic partition for one electron into disjoint balls of radius \(d/4\) around the centers and their exterior, with the ball cutoffs one on radii \(d/8\), and gradients bounded by \(C/d\). Sine and cosine transitions give the square-sum identity. Take products over the electrons. For real cutoffs \(\eta_j\) with \(\sum_j\eta_j^2=1\), expanding kinetic squares shows that the sum of localized energies exceeds the original by \(\sum_j\int|\nabla\eta_j|^2|\psi|^2\), here \(O(d^{-2})\) for a normalized vector. On each piece retain the internal energies with its assigned counts. Antisymmetry within each assigned class is preserved. Drop positive cross repulsions and exterior kinetic energies. All omitted attractions cost at most \(C/d\) times the piece mass. Exterior electrons can be assigned to any group without increasing its spectral bottom. This proves the lower bound by the finite minimum and continuity of each internal bottom.

It follows also that \(\bar E\) is continuous at noncollision points along sequences of already separated configurations. Pass to any subsequence of constant grouping, of which there are finitely many possibilities. Its groups can only split in the limit. Apply the cluster assertion inside each, then minimize over their counts, which is equivalent to minimizing over all final counts. Thus for any finite \(b\) the set \(\{\bar E\le b\}\) is compact and carries an ordinary continuous real energy function. This proves Part I.

## Part II. Moving one fragment to a finite separation

Here we prove the descent to a finite radius. Part VI compares the contacts obtained from different choices.

### Statement

Partition the nuclei into \(k\ge2\) nonempty fragments, with a designated nuclear center in each. Fix a collision-free internal shape for each fragment, centered at its designated nucleus. Write \(e_j(m)\) for the bottom of fragment \(j\)'s spectrum with \(m\) electrons at this shape, including \(e_j(0)\) for the nuclear repulsion. Choose a fragment \(A\) maximizing the binding of the first electron,
\[
e_A(0)-e_A(1)=\max_j \big(e_j(0)-e_j(1)\big).
\]

There exist a neighborhood of this tuple of internal shapes and a finite \(R_0\) with the following properties. Fix any shapes in that neighborhood, keeping them rigid during the motion, and fix all centers except that of \(A\). Write \(u(x)\) for the full molecular ground energy when the center of \(A\) is \(x\).

1. Wherever all center distances exceed \(R_0\), the continuous function \(u\) has a twice differentiable local upper support with strictly negative Laplacian in \(x\). In particular \(u\) is superharmonic there, including at ground-state degeneracies.
2. Let \(R>R_0\) and suppose all **fixed** centers have mutual distances \(>2R\). From any \(x\) at distance \(>R\) from them, one can move \(A\) continuously until its first contact with a sphere of radius \(R\) around a fixed center, keeping \(u\) strictly below its initial value after departure. This is a sublevel path. No monotonicity in the path parameter is asserted.

For a convergent sequence of internal shapes with all center separations diverging, the same choice of \(A,R\) therefore works eventually. Neither a common fragment spectral gap above individual ground states nor a neutral dissociation allocation is imposed.

### Choice of the moving fragment and localization

We use the HVZ threshold \(e_j(m-1)\) and strict binding through neutrality by Zhislin's theorem, as stated and checked in Part I. A distant approximate free electron shows \(e_j(m)\le e_j(m-1)\). For \(m\ge2\),
\[
e_j(m-1)-e_j(m)<e_j(0)-e_j(1).
\]
If the left side is zero, strict positivity of first binding suffices. Otherwise take a normalized ground eigenvector and split off the last electron. The remaining electrons contribute at least \(e_j(m-1)\), the last at least \(e_j(1)-e_j(0)\), and their mutual repulsion has strictly positive expectation. This split preserves antisymmetry in the remaining variables.

Write \(b_M=\min_{\sum m_j=M}\sum_j e_j(m_j)\) for the limiting shapes. A minimizing allocation of \(N\) electrons must occupy \(A\). Indeed \(N\ge k\), so if \(A\) were bare some other fragment would have at least two electrons. Transferring its last electron to \(A\) strictly lowers the sum. Also \(b_{N-1}>b_N\), since one can add an electron to a positive ion in a minimizing \(N-1\) allocation.

To prove assertion 1 by contradiction take a sequence of shapes converging to the given ones, all center separations tending to infinity, and points where the support conclusion fails. Denote normalized molecular ground eigenvectors by \(\Psi\), suppressing sequence indices. By the cluster localization argument in Part I, applied also with \(N-1\) electrons, the ionization gaps are bounded below by a constant \(g>0\). The same localization shows that the mass of assignments of electrons to fragments with nonminimizing limiting counts tends to zero. Indeed, each assignment with all electrons internal contributes at least its squared localized norm times its limiting energy sum up to a vanishing error. Exterior assignments cost at least \(b_{N-1}\) up to a vanishing error. The sum tends to \(b_N\), and the number of counts is finite.

Here are useful uniform tail estimates. For each electronic position \(z_i\), let \(\rho_i\) be its distance to the nearest nucleus. On functions antisymmetric in the remaining variables with \(\rho_i\ge T\) on their support, the form of \(H-E\), \(E=u(x)\), dominates \(g-N/T\), by dropping repulsions involving \(i\) and keeping the other \(N-1\) electrons. Choose \(T\) large. For a real bounded Lipschitz multiplier \(w=w(z_i)\),
\[
\langle w\Psi,(H-E)w\Psi\rangle
=\int |\nabla w|^2|\Psi|^2.
\]
The eigenvalue equation holds on the full space since \(H\) commutes with antisymmetrization. Use a cutoff vanishing for \(\rho_i\le T\) and equal to one for \(\rho_i\ge T+1\), multiplied by \(\exp(\alpha\min(\rho_i,L))\). The right side is bounded by \(2\alpha^2\|w\Psi\|^2+C_T\). Absorbing the first term for small \(\alpha>0\) gives a uniform norm bound independent of \(L\). The uniform infinitesimal kinetic form bounds on the Coulomb terms by Hardy's inequality then bound the full gradient norm of \(w\Psi\). Letting \(L\) increase gives exponentially small mass and squared gradient integrals where any electron is at distance \(\ge s\) from every nucleus, with constants uniform along the sequence.

By these bounds and the assignment statement, choose, after subselection, a labelled assignment with an electron in \(A\) and positive limiting mass in a fixed product of bounded balls about the assigned centers. Use coordinates \(\xi_i\) obtained by subtracting those centers. Local compactness of bounded \(H^1\) sets gives strong \(L^2\) convergence on a slightly larger product box, with nonzero limit on the original one. Spin components are included in this assertion.

### A strictly superharmonic upper support

Let \(d\) be the nearest distance from \(A\) to another center. No upper bound on the diameter in units of \(d\) is needed. Shift \(A\) by \(h\in\mathbb R^3\), and pull back the electronic coordinates by the same diffeomorphism on each electron,
\[
z\longmapsto z+h\,\chi((z-x)/d),
\]
using a smooth cutoff equal to one on the ball of radius \(1/4\) and zero outside radius \(1/2\), and the unitary Jacobian factor. Denote the pulled-back operator by \(H(h)\). The forms are twice differentiable for small \(h\). Indeed the change in each relative vector is bounded by \(C|h|/d\) times its length, also for nuclei which are carried by this map. Differentiated Coulomb kernels are thus bounded by constants times the original kernels, and the transformed kinetic coefficients and their derivatives are uniformly bounded. This is the local distortion of Part I (Hunziker, Theorem 1), with a cutoff adapted to the distance.

For the fixed state \(\Psi\),
\[
\left|\sum_{\ell=1}^3\langle\Psi,\partial_{h_\ell}^2H(0)\Psi\rangle\right|
\le C e^{-\beta d}
\]
for some \(\beta>0\). Every pulled-back potential kernel has the form \(|v+\lambda h|^{-1}\) for a scalar \(\lambda\) independent of \(h\) at fixed coordinates, hence its traced derivative vanishes away from coincidences. The relative-vector bound justifies differentiation and integration without delta terms. Kinetic derivatives are supported where an electron is in the transition annulus, at distance at least a fixed positive multiple of \(d\) from all nuclei. The tail estimates apply there.

We next prove that on the selected box some component \(f\) of the derivative of the potential has nonconstant variation at least of polynomial size in \(d^{-1}\). Kinetic derivatives vanish on this box. After passing to a subsequence, each other center relative to \(A\), divided by \(d\), tends to a finite nonzero vector or diverges in length. At least one is finite. There are two cases.

* If another fragment with a finite scaled center has an assigned electron, use this electron and one in \(A\). The mixed derivative of \(f\) in their coordinates comes solely from their mutual repulsion and equals, up to sign, a component of the third derivative of the Coulomb kernel. Some such component at the box origin has magnitude at least \(c_1 d^{-4}\) with \(c_1>0\), since the limiting third derivative is nonzero (take three radial derivatives).
* Otherwise all fragments with finite scaled centers outside \(A\) are bare in this assignment. For one electron of \(A\), the derivatives of \(f\) in its coordinate arise only from external charges. In scaled coordinates their limiting potential near zero is \(\sum_j Z_j^{\rm tot}/|y-a_j|\), summing the positive nuclear charges of the fragments with finite scaled centers \(a_j\). Its gradient is nonconstant near zero. Otherwise the analytic potential would agree with an affine function on the connected complement of finitely many points, contradicting its positive poles. Some positive-order Taylor derivative of a gradient component is nonzero. For its order \(p\ge1\), the corresponding derivative of \(f\) in that electron's coordinates has magnitude at least \(c_1d^{-2-p}\) at the box origin. Indeed finite internal offsets disappear on scaling, and all divergent scaled centers contribute zero in the limit of the rescaled derivative.

Set \(p=2\) in the first case. The degree-\(p\) Taylor polynomial of \(f\) on the box has nonconstant coefficient norm \(M\ge c_2 d^{-2-p}\), and its remainder is \(O(d^{-3-p})\) in \(C^1\) by differentiating the cross interactions. After subtracting its constant and dividing by \(M\), a subsequence converges in \(C^1\) to a nonconstant polynomial. Choose a smooth nonnegative cutoff \(\eta\) supported in the larger box, positive on the smaller one and symmetric within each assigned group. Write \(\mu\) for the \(\eta|\Psi|^2\)-weighted average of \(f\). Extend
\[
b=\eta(f-\mu)/M
\]
symmetrically to all permutations of the assignment and by zero elsewhere. Different assignments have disjoint boxes for large separations. With expectation in \(\Psi\), we have
\[
\langle b\rangle=0,\qquad
\langle fb\rangle\ge c_3 M,\qquad
\langle b\Psi,(H-E)b\Psi\rangle=\int|\nabla b|^2|\Psi|^2\le C .
\]
Indeed the rescaled weighted variance has positive limit, since a nonconstant polynomial cannot be constant on a set of positive Lebesgue measure, and the rescaled centered functions are uniformly bounded in \(C^1\).

For the chosen component \(\ell\) use the Rayleigh quotient of \(H(h)\) in \(\Psi-\tau M h_\ell b\Psi\), with small fixed \(\tau>0\). This is an upper support at zero. In its Laplacian the extra terms beyond the fixed-state estimate are
\[
-4\tau M\langle fb\rangle
+2\tau^2 M^2\langle b\Psi,(H-E)b\Psi\rangle .
\]
Here \(\partial_{h_\ell}H(0)\) is just multiplication by \(f\) where \(b\) is supported. The extra terms are at most \(-c_4 M^2\) for small enough \(\tau\), dominating the exponential error. Thus a strict upper support exists, contradicting the sequence. This proves the uniform neighborhood assertion. No differentiation of a possibly degenerate eigenvalue was used.

A twice differentiable upper support with negative Laplacian prevents any local minimum of \(u-v\) for harmonic \(v\). Comparison on bounded domains follows by taking an interior minimum if the boundary inequality fails. In particular \(u\) is superharmonic in the usual comparison sense. At every point a short line segment gives strict decrease relative to the initial value, using either a nonzero first derivative of the support or a negative second directional derivative.

**Quantitative two-fragment consequence.** For two fixed shapes with a unique minimizing allocation, both fragments neutral, there are \(\kappa>0\) and \(r_0<∞\) such that at each separation \(r\ge r_0\), in every orientation, either fragment's translation energy has a twice differentiable upper support with Laplacian at most \(-\kappa r^{-8}\) at the point of contact. Indeed if this failed, take configurations with \(r_j\ge j\) having no such support for \(\kappa=1/j\). Pass to convergent orientations by compactness. The limiting allocation remains uniquely neutral by rotation invariance. Every positive limiting mass assignment therefore has electrons in both groups. The mixed-derivative case above applies with \(d=r_j\) and \(p=2\), giving supports with Laplacian \(\le -c r_j^{-8}\) on the subsequence for a fixed \(c>0\), a contradiction. This argument allows arbitrary ground-state degeneracy. In particular the continuous translation energy satisfies \(\Delta u\le-\kappa r^{-8}\) distributionally on the exterior. Indeed \(\Delta(r^{-6})=30r^{-8}\) in three dimensions, so \(u+(\kappa'/30)r^{-6}\) satisfies the harmonic comparison principle for \(0<\kappa'<\kappa\) by strict upper supports. For a continuous function satisfying this comparison, its value at the center of each interior ball dominates its boundary mean by comparison with the Poisson integral. In dimension three the kernel on the radius-\(a\) sphere with normalized surface measure is \(a(a^2-|x|^2)/|x-\zeta|^3\) for \(|x|<a,\ |\zeta|=a\). Differentiation gives harmonicity, radiality of its integral and the center value give unit mass, and its mass away from an approaching boundary point tends to zero, giving the continuous boundary values. Integrating the mean inequality against a nonnegative smooth compactly supported test, transfer spherical averaging to the test by symmetry. Its mean minus the test is \(a^2\Delta/6\) applied to the test plus \(o(a^2)\) uniformly. Division and passage to the limit give the distributional inequality. Now let \(\kappa'\) increase to \(\kappa\).

### Reaching a contact sphere

Fix the other centers as in assertion 2. On their exterior domain \(\Omega\) outside the closed \(R\)-balls, let \(e\) be the limiting energy as \(|x|\to∞\), given by the minimum sum for \(A\) and the remaining fixed molecule. We first check that \(u<e\) occurs at arbitrarily large radii, even though there may also be repulsive directions.

Choose a minimizing allocation for this split. Every occupied group in it binds its last electron. For a neutral or positive group this is Zhislin's theorem. If a negative group had zero last binding, transferring that electron to the positive group would strictly lower the sum. Hence isolated ground states exist, with exponential tails by the same weighted estimate as above, now for the fixed split. Bare groups require no electronic state. Cut off each group's electronic positions at radius \(r/8\) about its own reference center, with the fixed group centered at the origin and \(x=r\omega\). For sufficiently large \(r\) all nuclei are within the corresponding balls. Smooth normalized cutoffs equal to one before radius \(r/16\) cost \(O(e^{-\gamma r})\) in internal energy by the multiplier identity, for some \(\gamma>0\). Translated supports are disjoint, so antisymmetrization and normalization give the same energy expectation as the product. Averaging each cross kernel over \(\omega\) with normalized measure gives exactly \(1/r\) by Newton's shell formula, since the difference of internal offsets has length less than \(r\). Thus
\[
\int_{S^2}u(r\omega)\,\frac{d\omega}{4\pi}
\le e+Q_A Q_{\rm rest}/r+O(e^{-\gamma r})
\le e+O(e^{-\gamma r}),
\]
where the two group charges sum to zero.

If \(u\ge e\) throughout a far tail, then \(u>e\) there by the strict support property. On some sphere of radius \(r_0\) in this tail, \(u-e\ge\delta>0\). Harmonic comparison on concentric annuli against the radial harmonic function having inner value \(\delta\) and outer value zero gives \(u-e\ge\delta r_0/r\) on sending the outer radius to infinity. This contradicts the averaged bound.

Now put \(a=u(x_0)\) at the initial point. Take the short strictly descending segment from \(x_0\) and let \(C\) be the component of \(\{u<a\}\cap\Omega\) containing its interior. If \(C\) is bounded, the infimum over its closure is attained. If \(C\) is unbounded and \(a\le e\), then \(\inf_C u<a\le e\), and the limit at infinity again gives attainment. If \(C\) is unbounded and \(a>e\), it contains the whole connected far tail since that tail lies in the strict sublevel. The preceding paragraph gives \(\inf_C u<e\), once again ensuring attainment. The minimum cannot be in \(C\) by strict superharmonicity, nor on a relative boundary in \(\Omega\), where \(u=a\). Thus some contact sphere contains a minimizing point of the closure with value strictly below \(a\). A small neighborhood of this point lies below \(a\) and meets just this sphere. From a point of \(C\) sufficiently close to it one can project radially to the sphere within that neighborhood. Join to this short terminal segment using path connectivity of the open connected set \(C\). This proves assertion 2.

### What the reduction gives

For a sequence converging to a separated \(k\)-fragment limit, apply the motion at fixed \(R\) and pass to a subsequence fixing the contacted fragment \(B\) and taking the limit of the displacement vector. All fixed centers were left unchanged, so the new limiting configuration has one finite pair \(A,B\) and \(k-2\) spectators diverging separately. By cluster convergence its limiting energy is at most the starting limiting energy. In the compactification by relative displacement vectors this passes to a stratum with one fewer fragment. The contacted pair may depend on the starting point, and its total charge in an optimal allocation may be nonzero. No common component of these different contact configurations, or continuous choice of the contact paths across starting configurations, follows from this descent argument alone.

## Part III. Two-fragment expansion with degenerate electronic ground spaces

### Statement and conventions

Use the nonrelativistic many-electron Coulomb Hamiltonian with kinetic energy \(-\Delta\) per electron, electron charge \(-1\), positive integral nuclear charges, antisymmetry including spin, and all nuclear repulsions included. Take two nonempty fixed, internally collision-free fragments \(A,B\). Their chosen origins are separated by \(r\omega\) with \(|\omega|=1\), and their orientations are \(U,V\in SO(3)\). Write \(t=1/r\). Let \(N_A,N_B\) be their total nuclear charges and \(N=N_A+N_B\). Denote by \(e_i(n)\) the spectral bottom of the isolated fragment \(i\) with \(n\) electrons. Assume
\[
e=e_A(N_A)+e_B(N_B)
<e_A(n)+e_B(N-n)\qquad(0\le n\le N,\ n\ne N_A).
\]
No assumption is made on the multiplicities of the two neutral ground energies or on equality of multipoles in different ground states.

Work in the product of the two separately antisymmetric neutral electron spaces, in body coordinates. Put \(H_0=H_A\otimes I+I\otimes H_B\). Let \(G=G_A\otimes G_B\) be its ground space, \(P\) the projection onto \(G\), \(Q=I-P\), and \(S=Q(H_0-e)^{-1}Q\) the inverse on \(Q\) extended by zero. By HVZ and Zhislin's theorem each isolated neutral energy lies strictly below its essential spectrum. Thus the ground spaces are finite dimensional, and \(H_0-e\ge gQ\) for some \(g>0\). The spectral inputs are given in Part I.

**Relation to Proposition 2.2.** In the arXiv version of [I. Anapolitanos, M. Olivieri and S. Zalczer, Proposition 2.2, (2.57), p. 25](https://arxiv.org/pdf/2212.11938v2#page=25), the setup is two fixed rigid neutral submolecules with fermionic spin, placed as \(\tau=(L,U,V)\) along the first coordinate axis, total electron number the sum of their nuclear charges. Their hypothesis (Neutr), equation (1.51), is exactly the strict allocation inequality above. Proposition 2.2 does not invoke their separate endpoint condition (Min). Their standing conventions (1.2), (1.5)–(1.9) include the nonrelativistic and semirelativistic models, units \(\hbar=c_{\rm light}=m_{\rm electron}=1\), small coupling \(\alpha\) and \(Z_k<2/(\pi\alpha)\) for every nucleus for semirelativistic stability. They state applicability to both models just after (2.57) and at the start of §2.3. In their notation the conclusion is
\[
 E_\tau=E_1+E_2+
 \min_{\Psi\in G_1\otimes G_2,\ \|\Psi\|=1}
 \left(\langle\chi_L^{\otimes N}\Psi,\widetilde I_\tau\chi_L^{\otimes N}\Psi\rangle
       -L^{-6}C_{\rm vdW}(\Psi,U,V)\right)+O(L^{-7}).
\]
Here \(G_j\) are the full isolated neutral ground spaces, \(\chi_L(x)=\chi(|x|/L)\) with smooth \(0\le\chi\le1\), one up to \(1/10\) and zero from \(1/8\) onwards (1.37), and \(\widetilde I_\tau\) is the interfragment interaction pulled back to body coordinates (2.3). With \(P\) the projection onto that full product space, \(Q=I-P\), \(H_0\) the isolated sum and \(f_{(U,V)}\) the dipole interaction of (1.54), their (1.55)–(1.57) give
\[
 C_{\rm vdW}(\Psi,U,V)=
 \big\langle Q f_{(U,V)}\Psi,\big((H_0-E_1-E_2)|_{\operatorname{ran} Q}\big)^{-1}
                 Q f_{(U,V)}\Psi\big\rangle.
\]
Their remainder notation in §1.3.1 means an absolute value bound uniform in both rotations for all sufficiently large \(L\). There is no restriction to decomposable vectors, no (Poles) condition and no derivative estimate on the actual energy error in this proposition.

We use this formula for comparison. The proof below computes the dipole coefficient directly from our unit-coupling potential and proves the nonrelativistic estimate for every charge allowed here, independently of the source's coupling conventions. The cutoff may start at \(r/16\) because of the exponential tails. No two-fragment expansion from this part is applied to an allocation tie.

Let \(x_i,y_j\) range over all body positions of the individual particles, nuclear and electronic, with corresponding charges \(q_i,q'_j\). Set \(K(z)=|z|^{-1}\) and
\[
W_{ab}=\frac{(-1)^a}{a!\,b!}
\sum_{i,j} q_i q'_j\,
\nabla^{a+b}K(\omega)[(Ux_i)^{\otimes a},(Vy_j)^{\otimes b}],
\qquad H_{ab}=P W_{ab}P\big|_G.
\]
In particular \(F=W_{11}=(U d_A)^T(I-3\omega\omega^T)(V d_B)\), where \(d_A=\sum_i q_i x_i\) and \(d_B=\sum_j q'_j y_j\). Define the matrices on the full ground space by
\[
D=(S^{1/2}F|_G)^*(S^{1/2}F|_G),\qquad
J=\sum_{\substack{a,b\ge1\\a+b\le5}} t^{a+b+1}H_{ab}-t^6 D .
\]

**Expansion.** Uniformly over \(S^2\times SO(3)^2\), the molecular energy satisfies
\[
E(r,\omega,U,V)= e+\lambda_{\min}(J)+O(t^7).
\]
The entries of all coefficient matrices are smooth. In quadratic-form order, with a constant \(\delta>0\) depending on the fixed shapes,
\[
D\ge \delta I,\qquad
\Delta_\omega D\ge-12D,\qquad
(\Delta_U+\Delta_V)D\ge-8D .
\]
Here the spherical Laplacian is nonpositive. Each rotation Laplacian is the sum of squared derivatives along rotations about three orthogonal unit axes with angle in radians, so its value on a coordinate of the defining representation is minus twice that coordinate. In these conventions
\[
\Delta_\omega H_{ab}=-(a+b)(a+b+1)H_{ab},\qquad
\Delta_U H_{ab}=-a(a+1)H_{ab},\qquad
\Delta_V H_{ab}=-b(b+1)H_{ab}.
\]
Only a value estimate is claimed for the error in the molecular energy.

### Exponentially localized trial vectors

Ground vectors of each fragment have exponential decay in the electron coordinates, also for their first derivatives. One proof is the weighted multiplier estimate in Part II, using the fixed positive ionization gap and then the bound of the maximum electron distance by a finite sum of individual exponential weights. Products and their finite linear combinations have this property as well. In particular for \(u\in G\), \(QFu\) has an exponentially weighted norm bounded by \(C\|u\|\), uniformly in the angular parameters.

The vectors \(v=SFu\) also have uniformly bounded exponentially weighted \(H^1\) norms for \(\|u\|\le1\). To see this, write \(f=QFu\), \(w=\exp(\alpha\min(\langle X\rangle,L))\), where \(X\) consists of all electronic body coordinates and \(\langle X\rangle=(1+|X|^2)^{1/2}\). This multiplier preserves the two antisymmetries. The form identity
\[
\langle wv,(H_0-e)wv\rangle
=\operatorname{Re}\langle wv,wf\rangle+\|\,|\nabla w|v\|^2
\]
follows from \((H_0-e)v=f\). Its left side is at least \(g(\|wv\|^2-\|Pwv\|^2)\). Exponential localization of an orthonormal basis of \(G\) gives \(\|Pwv\|\le C\|v\|\) for sufficiently small fixed \(\alpha\), independently of \(L\). The right side is at most \(C\|wv\|+\alpha^2\|wv\|^2\). Taking \(\alpha^2<g/2\), also small enough for the bound on \(wf\), gives a uniform norm bound. The Coulomb form bounds by Hardy's inequality then give the gradient bound. Let \(L\) tend to infinity. In particular, all fixed polynomial moments used below are bounded.

Choose a smooth quadratic partition of unity for one electron into the two center balls and the exterior. Use center cutoffs equal to one inside radius \(r/16\), vanishing outside \(r/8\), with derivatives of orders one and two bounded by \(C/r\) and \(C/r^2\). Use radial sine and cosine transitions so the exterior cutoff is smooth. The balls are disjoint. Denote by \(\chi\) the product cutoff for the reference assignment of the first \(N_A\) electrons to \(A\) and the rest to \(B\), expressed in body coordinates. Let \(\mathcal U\) map these coordinates to the physical configuration by the indicated rotations and translation. It acts trivially on spin. With \(\mathcal A\) the orthogonal antisymmetrizer over all \(N\) electrons, put
\[
Tz=\binom{N}{N_A}^{1/2}\mathcal A\mathcal U(\chi z),
\qquad Lu=T(u-t^3SFu).
\]
For separately antisymmetric vectors the distinct assignments have disjoint spatial supports and permutations within either fragment give identical signed terms. Consequently \(\langle Tz,Tz'\rangle=\langle\chi z,\chi z'\rangle\). In particular
\[
L^*L= I+t^6 (SF|_G)^*(SF|_G)+O(\exp(-\gamma r))
\]
for some \(\gamma>0\), since \(SFu\perp G\). For large \(r\), \(L\) is injective with uniformly bounded inverse on its range.

### The compressed Hamiltonian and its residual

On the reference support the cross potential in body coordinates is
\[
W=\sum_{i,j} q_iq'_j K(r\omega+Vy_j-Ux_i).
\]
For large \(r\), \(|Vy_j-Ux_i|\le r/4\) there. Taylor expansion to order five yields
\[
W=\sum_{\substack{a,b\ge1\\a+b\le5}} t^{a+b+1}W_{ab}
  +O\big(t^7(1+|X|)^6\big).
\]
Terms with either index zero vanish by the fixed neutral counts of the other group. Truncation after \(F\) likewise gives \(W=t^3F+O(t^4(1+|X|)^3)\). All constants are uniform by the separation of the Taylor arguments from zero.

Let \(H\) denote the physical molecular operator. It commutes with the full antisymmetrizer. For \(z=u-t^3v\), \(v=SFu\), one can evaluate \((H-e)Lu\) on the reference assignment and then apply the same normalized antisymmetrization. Its reference expression is
\[
\chi\big(-t^3 QFu+W(u-t^3v)\big)+[H_0,\chi]z .
\]
The commutator is exponentially small in norm for unit \(u\) by the first-derivative estimates. Indeed it contains only products with cutoff derivatives in the tails. The Taylor bounds therefore give
\[
(H-e)Lu=t^3 T(PFu)+O(t^4)\|u\|
\]
in Hilbert norm. In particular if \(\Pi\) projects onto \({\rm ran}(L)\) then
\[
\|(I-\Pi)(H-e)L\|\le Ct^4,
\]
since \(T(PFu)-L(PFu)=O(t^3)\|u\|\).

For the quadratic form on \(Lu\), insert this same reference expression before dropping any Taylor terms. Up to exponentially small errors the internal cost is \(t^6\langle v,(H_0-e)v\rangle=t^6\langle u,Du\rangle\). The two mixed interaction terms sum to \(-2t^6\operatorname{Re}\langle v,Fu\rangle+O(t^7)\|u\|^2=-2t^6\langle u,Du\rangle+O(t^7)\|u\|^2\). The interaction quadratic in \(v\) costs \(O(t^9)\|u\|^2\). Finally the uncorrected interaction gives the compressed multipole sum with error \(O(t^7)\|u\|^2\). Thus
\[
L^*(H-e)L=J+O(t^7)
\]
in operator norm. The isometry \(L(L^*L)^{-1/2}\) changes this compression by \(O(t^9)\), since \(\|J\|=O(t^3)\) and \(L^*L-I=O(t^6)\). This construction gives upper bounds from any individual \(u\in G\) and retains the exact electron count in each assigned ball.

### Uniform lower bound on the complementary space

There is a constant \(g_0>0\) such that for large \(r\) and every form-domain vector \(\psi\perp{\rm ran}(L)\) of the fully antisymmetric system,
\[
\langle\psi,(H-e)\psi\rangle\ge g_0\|\psi\|^2 .
\]
For a proof, use the product of the three-way one-electron quadratic partitions above. The kinetic localization error is \(O(r^{-2})\|\psi\|^2\) by the sum-of-squares gradient identity. On each assignment the negative cross attractions cost at most \(C/r\) pointwise. Electrons assigned to the exterior are a distance at least \(r/16\) from each center, while all internal nuclear offsets are bounded. Drop the positive cross repulsions and exterior kinetic energies. Antisymmetry within each assigned group is preserved.

Non-neutral allocations of all electrons to the two balls have a fixed positive gap above \(e\) by assumption. For assignments with exterior electrons, the sum of the two internal spectral bottoms also exceeds \(e\) by a fixed amount. Indeed, the total assigned count is less than \(N\), so there is a positive ion to which one can add an electron with strict binding. Continue until all electrons are assigned and use the minimality of \(e\). There are finitely many counts.

For the reference neutral assignment, set \(\phi=\chi\mathcal U^*\psi\). Orthogonality to \(Lu\) implies
\[
\langle\phi,u\rangle=t^3\langle\phi,SFu\rangle\qquad(u\in G).
\]
This follows by moving the antisymmetrizer onto \(\psi\). Hence \(\|P\phi\|\le Ct^3\|\phi\|\). The internal energy above \(e\) on this piece is at least \(g(1-C^2t^6)\|\phi\|^2\). The other neutral assignments give the same bound by permutation. Summing all lower bounds, using that the squared localized norms sum to \(\|\psi\|^2\), and absorbing the errors proves the claim.

Write a unit form-domain vector as \(p+q\) with \(p=\Pi(p+q)\). The residual and complementary bounds give, with \(\lambda\) the lowest eigenvalue of the isometric compression of \(H-e\),
\[
\langle p+q,(H-e)(p+q)\rangle
\ge \lambda\|p\|^2+g_0\|q\|^2-2Ct^4\|p\|\|q\|
\ge \lambda-C't^8 ,
\]
since \(|\lambda|=O(t^3)\). The matching upper bound \(\lambda\) follows by taking \(q=0\). This proves the expansion, without selecting a particular molecular eigenvector at any crossing.

### Positivity and angular identities

Suppose \(\langle u,Du\rangle=0\) for \(u\in G\). The reduced inverse has zero kernel on \(Q\), hence \(Fu\in G\). The real polynomial \(F\) is separately affine in the coordinates of each electron and satisfies \(\Delta_X F=0\). Subtracting \(F(H_0-e)u=0\) from \((H_0-e)(Fu)=0\) gives
\[
\nabla_X F\cdot\nabla_X u=0
\]
in distributions and almost everywhere. The polynomial products here are locally legitimate by the form equation and local Sobolev regularity. The Hessian of \(F\) is a constant real symmetric nonzero matrix: its mixed block for any one electron from each fragment is \(U^T(I-3\omega\omega^T)V\). Choose a unit eigenvector \(b\) with nonzero eigenvalue \(\lambda\). Writing \(\nabla F=(\nabla^2F)X+d\), put \(s(X)=b\cdot X+(b\cdot d)/\lambda\), so that \(\nabla F\cdot\nabla s=\lambda s\). The weak product rule, summed over spin, gives
\[
{\rm div}\big(s^2\nabla F\,|u|^2\big)=2\lambda s^2|u|^2 .
\]
Integrate against cutoffs tending to one on expanding balls. The boundary term tends to zero by exponential localization. Thus \(s u=0\) almost everywhere, forcing \(u=0\) since a proper hyperplane has measure zero. This proves strict positivity even for entangled \(u\). Compactness of the unit sphere of \(G\) and the angular parameter space gives uniform positivity.

The tensor \(\nabla^{a+b}K\) is trace free off zero by harmonicity. Its components are harmonic homogeneous functions of degree \(-(a+b+1)\), giving the stated spherical eigenvalue by the polar Laplacian. At fixed \(\omega,V\), every monomial contraction in \(W_{ab}\) is a homogeneous harmonic polynomial of degree \(a\) in \(Ux_i\) by trace freeness, and likewise of degree \(b\) in \(Vy_j\). The sum of squares of the infinitesimal rotations acts as the spherical Laplacian on such polynomials. Compression preserves all three identities.

Finally \(B=S^{1/2}F|_G\) is linear in each rotation matrix with the other held fixed, and of spherical degree two in \(\omega\). Thus \(\Delta_U B=\Delta_V B=-2B\) and \(\Delta_\omega B=-6B\). The product rule applied to \(D=B^*B\) adds a positive semidefinite sum of squares of first derivatives to the terms \((\Delta B)^*B+B^*(\Delta B)\). This gives all the asserted inequalities.

## Part IV. Angular attraction for two fixed neutral fragments

This part concerns a finite-dimensional angular problem arising at a fixed two-fragment limit of PC-587. It establishes connectivity of the strictly attractive product regions, a contact property for negative eigenvalue components of a limiting matrix, and a description of its possible singularities. It does not identify the full molecular energy with that matrix or assert uniform control for changing fragment shapes.

### 1. Setting and conclusions

Use the angular space
\[
 \mathcal A=S^2\times SO(3)\times SO(3),\qquad \xi=(\omega,U,V),
\]
where \(\omega\) is the direction of the relative center displacement and \(U,V\) rotate the two bodies. We keep the redundant common rotation. For each body let \(E_i\) be a nonzero finite-dimensional complex Hilbert space, representing the isolated ground eigenspace. Its rank-\(a\) moment \(M^{(i)}_a\) is a symmetric trace-free spatial tensor with Hermitian operator entries on \(E_i\). The charges are neutral, so ranks start at one. For unit vectors \(v\in E_1,\ w\in E_2\) write
\[
 A_a(v)=\langle v,M^{(1)}_a v\rangle,
 \qquad B_b(w)=\langle w,M^{(2)}_b w\rangle
\]
for the real expectation tensors of the two bodies. Write \(a(v),b(w)\) for their first nonzero ranks, with value \(+∞\) if all vanish.

For fixed tensors \(A,B\) of ranks \(a,b\) use the angular coupling
\[
 F_{A,B}(\xi)=c_{ab}\,(UA\otimes VB):D^{a+b}|x|^{-1}\big|_{x=\omega},
 \qquad c_{ab}\in\mathbb R\setminus\{0\}.
 \tag{1}
\]
Here rotations act on every spatial index, the colon contracts all indices, and the derivative is taken in Euclidean space. The constant can include all sign and normalization conventions. Let \(H_{ab}\) denote the same pairing of operator moments on \(E_1\otimes E_2\). Its expectation in \(v\otimes w\) is (1) for \(A_a(v),B_b(w)\). The formal expansion to be studied is
\[
 J(t,\xi)=\sum_{a,b\ge1,\ a+b\le5}t^{a+b+1}H_{ab}(\xi)-t^6D(\xi),
 \qquad t=1/r>0.                                                 \tag{2}
\]
Assume \(D\) is smooth Hermitian and the product expectations \(G_{v,w}=\langle v\otimes w,D(v\otimes w)\rangle\) obey
\[
 G_{v,w}>0,\qquad \Delta_\omega G_{v,w}\ge-12G_{v,w}.
 \tag{3}
\]
We use \(\Delta=\operatorname{div}\nabla\). Part III proves (3) for our dispersion form on the entire ground space. In particular the differential bound follows from the squared norm of a vector with spherical eigenvalue \(-6\). The matrix results below at rank sum at most four need only boundedness of \(D\).

For a unit product put \(k=a(v)+b(w)\), and write \(F\) for (1) at its first ranks if they are finite. Define its **attractive region** by
\[
 \mathcal P_{v,w}=
 \begin{cases}
 \{F<0\},& k\le4,\\
 \{F-G_{v,w}<0\},&k=5,\\
 \mathcal A,& k>5 .
 \end{cases}
 \qquad \mathcal P=\bigcup_{v,w}\mathcal P_{v,w}.
 \tag{4}
\]
These are strict leading inequalities. On a compact subset of one such region its product expectation in (2) is negative for all sufficiently small \(t\). A compact subset of \(\mathcal P\) admits a finite cover by smaller neighborhoods on whose closures definite products work. Thus the least eigenvalue is negative throughout this compact subset for all sufficiently small \(t\).

**Theorem 1.** Every region in (4) is nonempty and path connected. The union \(\mathcal P\) is path connected even when ranks vary with the electronic vectors.

**Theorem 2.** Suppose \(K=\max_{v,w}(a(v)+b(w))\le4\). For the weighted limit \(M\) of (2) defined in §4, every component of \(\{\lambda_{\min}(M)<0\}\) meets \(\mathcal P\). In fact the intersection can be reached with \(U,V\) fixed by varying only \(\omega\) in the same negative component. The limit is positive definite on the interior of its positive semidefinite set in \(\mathcal A\). For fixed \(U,V\), on any open spherical patch where \(M\ge0\), kernel vectors can occur only in the product of the two grade-two spaces. In particular there are none if one body's maximum first rank is one.

### 2. Connectivity at fixed tensors

For fixed nonzero \(A,B\), (1) is a nonzero spherical harmonic of degree \(a+b\) in \(\omega\) for **each** fixed \(U,V\). In fact the derivative tensor of order \(l\) of \(|x|^{-1}\) is trace-free by harmonicity. Its top term is \((-1)^l(2l-1)!!\,x^{\otimes l}|x|^{-2l-1}\), with the other terms containing Kronecker deltas, as follows inductively by differentiation. On the unit sphere it therefore equals \((-1)^l(2l-1)!!\) times the trace-free projection of \(\omega^{\otimes l}\). The coupling is a nonzero multiple of the highest harmonic projection of the polynomial product \((UA)(x)(VB)(x)\), where a tensor gives its homogeneous polynomial by contraction against copies of \(x\). By the harmonic decomposition of homogeneous polynomials (multiplication by \(|x|^2\) is adjoint to the Laplacian for the monomial norm squared \(\nu!\), as detailed in Part V §4), a zero projection would imply divisibility by \(x_1^2+x_2^2+x_3^2\). This quadratic is irreducible even over the complex numbers, since a product of two linear forms has matrix rank at most two. It cannot divide a nonzero harmonic factor, by the same decomposition. This proves nonvanishing and also injectivity of the coupling as a function of either tensor for any fixed nonzero other tensor and fixed rotations, with output a function on the sphere.

For comparison, [Anapolitanos–Lewin, Proposition 1.13, p. 22](https://arxiv.org/pdf/1809.06110v2#page=22) gives for nonzero leading scalar moments of positive ranks with sum in \(\{2,3,4\}\), at fixed separation direction, a \(\delta_0>0\) such that \(\{(U,V):F^{(a,b)}(U,V)<-\delta\}\) is nonempty and path connected for every \(0<\delta<\delta_0\). We prove the following strict-sign assertion directly, including the rank pairs of sum five needed here.

We will use the following elementary form of the strong minimum principle in Parts IV–V. A real analytic Laplace eigenfunction on the connected sphere or angular product, nonnegative near a zero, vanishes identically. Otherwise in coordinates orthonormal at that point its first nonzero Taylor term has positive degree and is harmonic for the Euclidean Laplacian, by the lowest-order terms of the equation. It has zero spherical mean by the polar Laplacian and integration on the sphere, hence takes both signs. Analyticity then rules out such a one-sided zero. All applications below are to analytic eigenfunctions, including scalar matrix expectations on a single grade.

**Lemma 2.1.** If \(\min(a,b)\le2\), then \(\{F_{A,B}<0\}\) is path connected in \(\mathcal A\).

*Proof.* Simultaneous rotation preserves the coupling. A path of rotations takes \(V\) to the identity while rotating \(U,\omega\) with it. Exchange bodies if necessary to put the smaller rank first. The potential of the second tensor, including the constant in (1), is
\[
 V_B(x)=c_{ab} B:D^b |x|^{-1}
       =|x|^{-b-1}Y(x/|x|),
\]
with \(Y\) a real nonzero spherical harmonic of degree \(b\). The set where \(Y\) and its spherical gradient both vanish is finite. Indeed in analytic normal coordinates around such a zero, the leading homogeneous term of its Taylor series is a nonzero planar harmonic polynomial of degree \(j\ge2\), by the eigenfunction equation. The gradient of that polynomial has norm \(c|x|^{j-1}\) for a positive constant \(c\), by the planar harmonic polynomial formula. Higher terms cannot cancel it close to the origin except at the origin. The singular nodal set is closed and discrete in a compact sphere.

If \(a=1\), then \(F=(UA)\cdot\nabla V_B(\omega)\). The gradient vanishes only at the singular nodal points just described, by homogeneity. The remaining directions are path connected. At each such direction the allowed unit first axes form an open hemisphere. The map from frames to unit axes has circle fibers and local sections obtained by projecting a fixed transverse vector to the perpendicular plane, normalizing and completing by a cross product. Subdivision therefore lifts any path of axes, with the remaining endpoint choice adjustable along a circle. In particular the allowed frames over a hemisphere are path connected. Along any path of admissible directions continuously lift the choice of first axis \(-\nabla V_B/|\nabla V_B|\) to frames. This connects any two allowed frames after paths in the endpoint fibers.

If \(a=2\), take a fixed oriented eigenbasis of \(A\), writing its ascending eigenvalues as \(a_1\le a_2\le a_3\). Then
\[
 F=\operatorname{tr}(UAU^T C(\omega)),\qquad C(\omega)=D^2 V_B(\omega).
\]
The matrix \(C\) is real symmetric and traceless. Euler's identity gives \(C\omega=-(b+2)\nabla V_B\), so its zero set is finite. At a positive maximum of \(Y\) the radial eigenvalue is \((b+1)(b+2)Y>0\), the mixed block is zero and the tangential block is \(\operatorname{Hess}_{S^2}Y-(b+1)Yg_{S^2}\), negative definite. At a negative minimum the signs reverse. A path between the two in the complement of the zero set therefore encounters a nonzero \(C\) with eigenvalues \(t_0,0,-t_0\), \(t_0>0\).

Here are details on frames, since passage from the orbit of a symmetric matrix to the rotation group can introduce discrete sign choices. At each direction with \(C\ne0\), the minimum trace is strictly negative. Averaging over frames gives zero and the trace is nonconstant, as is seen by interchanging unequal eigenvalues of the two nonzero traceless matrices. From any negative frame one can reach a minimizing frame without exceeding the initial trace. Minimize the trace on the connected component of the compact sublevel through the starting point. This compact semialgebraic set has finitely many components, each relatively open and path connected by Part I, so this component minimum is a local minimum in the full frame space. Its first variation implies that \(UAU^T\) commutes with \(C\). Rotating within any repeated eigenspaces of \(A\) diagonalizes the other matrix without changing the trace. Such rotations can be taken proper by choosing eigenvector signs. For an aligned frame with assigned eigenvalues \(c_i\) of \(C\), rotating columns \(i,j\) through angle \(\theta\) changes the trace by
\[
 (a_j-a_i)(c_i-c_j)\sin^2\theta .
\]
Consequently every minimum aligns the ascending eigenvalues of \(A\) with descending eigenvalues of \(C\), allowing ties. Conversely all such alignments have the same trace as a global minimum.

Transport a minimizing frame to a prescribed target direction along a piecewise great-circle path avoiding \(C=0\). By [Rellich's theorem as stated by Parusiński–Rainer, Theorem 2.1, p. 7](https://arxiv.org/pdf/2308.01299v3#page=7), a finite Hermitian matrix real analytic in one real parameter admits locally real analytic eigenvalues and an analytic orthonormal eigenframe. Here \(C\) is real symmetric and analytic on an open interval about each closed arc. To ensure real frames, group identical analytic eigenvalue branches locally. The sum of the rank-one projections in each group is real off isolated crossings, since it projects onto a real eigenspace complexified, hence real everywhere by continuity. Project a real basis at the center and apply Gram–Schmidt nearby. Subdivide the arcs finitely so that each closed piece has such a frame extending across its endpoints. Eigenvalues exchange order only finitely many times on the arc, ignoring identical branches. Pause at each tie and rotate within the repeated eigenspace, choosing signs so the change has positive determinant on that eigenspace. This keeps the trace fixed there and permits continuation in sorted order. The same procedure accommodates the initial frame and changes of arc. Thus the trace remains strictly negative throughout.

If \(A\) has three distinct eigenvalues, choose the target with spectrum \(t_0,0,-t_0\). The four signed ordered frames of positive orientation are connected within the strict negative set. Rotate by \(\pi\) in either adjacent coordinate plane. The trace interpolates by squared sine from its minimum to \(t_0(a_2-a_3)\) or \(t_0(a_1-a_2)\), both strictly negative. The resulting paired flips generate all even sign changes. If \(a_1<a_2=a_3\), choose instead a target with two positive eigenvalues of \(C\). The allowed distinguished axes \(e\) satisfy \(e^TCe>0\). This set is connected since orthogonally shrinking the component in the negative eigenspace and renormalizing retracts it to the unit circle in the positive plane. Its frame fibers are circles. For \(a_1=a_2<a_3\) choose the target with two negative eigenvalues and use \(e^TCe<0\) in the same way. In every case the transported frames can be joined at the target. This proves the lemma. \(\square\)

The rank-sum-five case uses dispersion as well. Any component of \(\{F/G<1\}\) contains a local minimum of \(F/G\), by compactness and the boundary value one. At such a minimum with \(h=F/G>0\), the product rule in the spherical variable would give
\[
 G\Delta_\omega h=-30hG-h\Delta_\omega G\le -18hG<0,
\]
a contradiction. Hence each component meets \(\{F\le0\}\), the closure of the connected strict negative set. The closure assertion follows for each fixed pair of rotations since a nonzero spherical harmonic of positive degree changes sign in every neighborhood of each zero by the strong minimum principle. Thus the dispersion-corrected region is connected. It is open in a manifold, hence path connected.

### 3. Changing the electronic product

We use the following comparison. If \(g>0\) on a domain \(O\) and \(-\Delta g\ge\mu g\), then for every compactly supported Lipschitz function \(u\) there,
\[
 \int_O (|\nabla u|^2-\mu u^2)
 =\int_O g^2|\nabla(u/g)|^2+
     \int_O\left(\frac{-\Delta g}{g}-\mu\right)u^2 .
 \tag{5}
\]
This follows by expanding the square and integrating by parts. In particular if \(f\) is an eigenfunction with \(-\Delta f=\lambda f\), and \(O\) is a connected component of \(\{f<0\}\), testing with \(u=(-f-\epsilon)_+\) on \(O\) and sending \(\epsilon\) down to zero gives \(\lambda\ge\mu\). In fact, testing the eigenfunction equation gives \(\int |\nabla u|^2=\lambda\int(-f)u\). Equality of the eigenvalues forces \(-f/g\) constant on \(O\), by restricting the first integral on the right of (5) to arbitrary compact subsets. We only use this comparison on compact ambient manifolds, where the truncated functions have support compactly contained in \(O\).

Each coupling (1) is a joint eigenfunction of the spherical Laplacian and the two rotational Laplacians with negative eigenvalues of magnitudes
\[
 (a+b)(a+b+1),\qquad a(a+1),\qquad b(b+1),
\]
respectively. Indeed the sum of the squares of the three unit infinitesimal rotations on degree-\(j\) harmonic tensors is the spherical Laplacian on their homogeneous polynomials restricted to the sphere. Normalize the two rotation metrics this way.

If two such couplings \(f,g\) have disjoint strict negative sets in \(\mathcal A\), then \(g\ge0\) on any component of \(\{f<0\}\), strictly positive there by the strong minimum principle and analyticity. Apply (5) with the product Laplacian. Reversing roles shows that the two eigenvalues are equal, so \(g=-cf\) for some \(c>0\), first on the component and then everywhere by analyticity. The individual rotational eigenvalues now force identical ordered rank pairs.

If a product has rank sum greater than five, its region is all of \(\mathcal A\). Otherwise take two products. Their strict electrostatic regions intersect unless the couplings are negative multiples of one another. In that exceptional case join the products by a continuous path of normalized product vectors. An intermediate product with a different rank pair, or with coupling outside the line of the two original couplings, has a strict electrostatic region intersecting both. Such an intermediate product must occur. If ranks were unchanged and all the couplings collinear, the continuous real scalar on this line would change sign and pass through zero, contrary to the nonvanishing in §2. Combining this with the fixed-product results proves Theorem 1.

### 4. The weighted matrix when \(K\le4\)

On each body separately start with \(E^1=E_i\). Define \(E^{j+1}\subseteq E^j\) to be the common kernel, **on** \(E^j\), of all entries of the compressed tensor \(P_{E^j}M^{(i)}_j P_{E^j}\). Let \(V_j=E^j\ominus E^{j+1}\) be the grade-\(j\) space, denoting the corresponding grade spaces on the second body by \(W_j\). All lower-rank moments compress to zero on \(E^j\), so every nonzero vector there has first rank at least \(j\). The maximum first ranks of the bodies sum to \(K\), and both are at most three. Thus these orthogonal decompositions terminate by grade three. The compressed rank-\(j\) entries on \(V_j\) have trivial common kernel, since they are Hermitian on \(E^j\) and kill \(E^{j+1}\). The same holds for \(W_j\).

For entries between grades \(i,i'\), rank \(a\) must satisfy \(a\ge i\) if the grades coincide and \(a\ge\min(i,i')+1\) otherwise. In the second case the additional vanishing at the smaller rank is exactly the common kernel condition. Since the grades differ by at most two, in all cases \(a\ge(i+i')/2\). The corresponding assertion holds on the second body.

On \(V_i\otimes W_j\) let \(S\) be multiplication by \((i+j)/2\). Define
\[
 M(\xi)=\lim_{t\downarrow0}t^{-1}t^{-S}J(t,\xi)t^{-S}.                    \tag{6}
\]
This is a congruence times a positive scalar before taking the limit, so it preserves the existence of a strictly negative direction at each positive \(t\). The rank bounds just proved make every exponent nonnegative, and the dispersion exponent is at least \(5-K>0\). Thus convergence is uniform. The only surviving block from \((i',j')\) to \((i,j)\) is the corresponding block of \(H_{ab}\) with
\[
 a=(i+i')/2,\qquad b=(j+j')/2,
\]
and the block is zero if either index is nonintegral. In particular the possible coupling between grades one and three is retained.

With \(\{A,B\}=AB+BA\), the spherical harmonic identity in §2 implies
\[
 \Delta_\omega M=-\{S^2+S,M\}-2SMS.                                       \tag{7}
\]
Indeed the eigenvalue magnitude on an entry with weights \(s_i,s_j\) is \((s_i+s_j)(s_i+s_j+1)\). The same formula holds for \(\Delta_U\) with \(S\) replaced by the first-body half-grade, and for \(\Delta_V\) with the second-body half-grade.

### 5. Every negative component reaches product attraction

Fix \(U,V\). Suppose that a connected component \(O\) of \(\{\lambda_{\min}(M)<0\}\) on the sphere misses \(\mathcal P\). Write \(u=-\lambda_{\min}(M)>0\) on \(O\), and set \(\Lambda=K(K+1)\). This function is Lipschitz and zero on the boundary. At any point choose a unit minimizing vector \(\psi\). Since \(M\psi=-u\psi\) and \(M\ge-uI\), (7) gives
\[
 \langle\psi,\Delta_\omega M\psi\rangle
 =2u\langle\psi,(S^2+S)\psi\rangle-2\langle S\psi,M S\psi\rangle
 \le 2u\langle\psi,(2S^2+S)\psi\rangle\le\Lambda u .                     \tag{8}
\]
Thus \(\Delta_\omega u\ge-\Lambda u\) in distributions. To see this directly, \(-\langle\psi,M(\cdot)\psi\rangle\) with the vector held fixed touches \(u\) from below. On geodesic circles of small radius \(h\) centered in any compact subset of \(O\) the mean of \(u\) is at least its central value minus \(h^2\Lambda u/4+O(h^3)\), by (8) and a Taylor expansion uniform in the unit vector. Multiply by a nonnegative smooth test function supported in the compact subset, use symmetry of spherical circle averaging to move the average to the test function, subtract the central term, divide by \(h^2/4\), and pass to the limit.

Choose a product realizing the maximal rank sum \(K\). Its electrostatic coupling \(g\) is nonzero on the sphere as a function, and nonnegative on \(O\) since this component misses \(\mathcal P\). It is therefore positive there and \(-\Delta_\omega g=\Lambda g\). Apply (5) to \(v=(u-\epsilon)_+\) on \(O\). The distributional inequality, tested by \(v\) using nonnegative smooth approximation, gives
\[
 0\le\int_O g^2|\nabla(v/g)|^2
   =\int_O (|\nabla v|^2-\Lambda v^2)
   \le \epsilon\Lambda\int_O v.
\]
Hence \(u=cg\) on \(O\) with \(c>0\). In particular \(u\) is smooth and solves the eigenfunction equation there. The lower support used in (8) now gives equality throughout (8), since the Laplacian of a smooth lower support cannot exceed that of \(u\) at contact. Every minimizing vector must therefore belong to the eigenspace \(S=K/2\).

This top space, if nonzero, is a single product \(V_a\otimes W_b\), where \(a,b\) are the respective maximal first ranks. Indeed no grade exceeds the corresponding maximum. Its diagonal block is the coupling of the two compressed rank-\(a,b\) tensors. Every unit product in it has nonzero moments at precisely these first ranks. Choose a point in \(O\), freeze a minimizing vector there and let \(f\) be its scalar expectation on the sphere. It is an eigenfunction of magnitude \(\Lambda\), negative at that point. Its negative component through that point lies in \(O\). Every product expectation in the top block is nonnegative on this component. Formula (5) gives that every such expectation is proportional to \(-f\) on the entire sphere.

Fixing a unit vector of the second factor and using injectivity from §2 forces the first factor's rank-\(a\) expectation tensors to lie on one real line. Reversing factors gives the same for the second. Polarization of the Hermitian entries now shows that the compressed tensors have the form \(A\otimes P\) and \(B\otimes Q\) for fixed real spatial tensors and fixed Hermitian operators. Indeed every real functional annihilating the spatial line gives a Hermitian matrix with all quadratic forms zero. The entire top block is therefore \(F_{A,B}P\otimes Q\). It has an orthonormal product eigenbasis, in contradiction to a negative expectation where all its product expectations are nonnegative. This proves the first assertion of Theorem 2, since a component on the sphere at fixed rotations lies in a component in \(\mathcal A\).

### 6. Singularities in positive semidefinite patches

Suppose first that \(M\ge0\) on an open spherical patch for fixed rotations. At an interior point with \(M\psi=0\), (7) and the minimum test imply
\[
 0\le\langle\psi,\Delta_\omega M\psi\rangle
       =-2\langle S\psi,M S\psi\rangle\le0.
\]
Thus the kernel is invariant under \(S\) and decomposes by total grade. A nonzero total-grade vector in the kernel has a scalar expectation which is a spherical harmonic, nonnegative on the patch and zero at the chosen point. By the strong minimum principle it is zero on a neighborhood. Positive semidefiniteness makes the vector a kernel vector there, and real analyticity of the matrix entries continues this identity to the whole sphere.

For \(K\le4\), the diagonal blocks at each fixed total grade do not couple different product grades. Indeed if one body has maximum rank one the total grade determines both indices. Otherwise both maxima are two, and the only ambiguity is \((1,2)\) versus \((2,1)\), whose cross block is zero by §4. Thus each product-grade component of the preceding vector is killed by its diagonal block for the entire sphere.

We exclude such a vector whenever one of the two grades is one. Absorb the fixed rotations into the tensors and suppose the first grade is one. Write \(D_1,D_2,D_3\) for the three compressed dipole entries here, unrelated to the dispersion in (2), and \(B(X)\) for the second compressed moment polynomial in a spatial vector \(X\). These two tuples each have trivial common kernel. For any nonzero vector in either factor its expectation tensor cannot vanish. Otherwise its products with arbitrary vectors of the other factor have zero quadratic form on the patch, hence are killed by this positive semidefinite block over the entire sphere. Choose a nonzero moment entry on each factor acting nontrivially on the chosen vectors. Taking a product matrix element against suitable test vectors gives a coupling of two nonzero, possibly complex, harmonic tensors, impossible by §2.

Now fix a unit second-factor vector. Expectation in this vector leaves a Hermitian linear combination of the dipole entries with real coefficients, positive semidefinite on the patch. Its integral over a smaller open patch is positive definite. Indeed for each nonzero first-factor vector the scalar coupling is nonnegative and cannot vanish on an open set by §2. Hence some real combination of the dipole entries is positive definite. Rotate axes to have \(D_3>0\).

If \(\phi\) were killed by the diagonal block for every direction, the highest harmonic projection argument from §2, applied entrywise, would give
\[
 \left[\left(\sum_{j=1}^3 X_jD_j\right)\otimes B(X)\right]\phi=0
 \quad\text{for all }X\in\mathbb C^3\text{ with }X_1^2+X_2^2+X_3^2=0.       \tag{9}
\]
Here the tensor product operator acts on \(\phi\). The first matrix is invertible at \(X=(1,0,\mathrm i)\), since \(D_3^{-1/2}D_1D_3^{-1/2}\) is Hermitian. Thus \((I\otimes B(X))\phi=0\) on a dense subset of the complex null cone and hence everywhere on it. For completeness the cone is parametrized surjectively by
\[
 (z,w)\longmapsto(z^2-w^2,\mathrm i(z^2+w^2),2zw).
\]
The determinant pulled back to these parameters is a nonzero polynomial, proving the density assertion. A polynomial vanishing on the cone is divisible by the defining quadratic, as is seen by division in \(X_3\) and testing the two generic roots. Each entry of \((I\otimes B(X))\phi\) is harmonic, so all vanish identically by harmonic decomposition. This forces \(\phi=0\) by the trivial common kernel on the second factor. This proves the fixed-rotation assertion.

It remains to exclude a grade-\((2,2)\) kernel on a patch open in all angular variables. If a vector in this block is killed at an interior point, its expectation is a joint eigenfunction on \(\mathcal A\), nonnegative nearby. The strong minimum principle for the product Laplacian gives vanishing on a neighborhood. As before, positivity and analyticity imply that the block kills this same vector throughout \(\mathcal A\).

The rotations of the bilinear form (1) at one fixed direction span all bilinear forms on the two complexified trace-free quadrupole spaces. Indeed the form is nonzero by §2 and rotation covariance. To see the required spanning property directly, identify the quadrupoles with traceless symmetric matrices, acted on by \(A\mapsto RAR^T\). The linear span of these actions is a closed algebra in finite dimension. Averaging over rotations fixing a real unit vector \(n\) gives the rank-one orthogonal projection onto \(nn^T-I/3\), since an invariant symmetric matrix is scalar in the perpendicular plane and has no mixed terms. Left and right multiplication by rotation actions place the two lines of this rank-one operator independently on any such axes. The matrices \(nn^T-I/3\) span the complexified space, since a traceless symmetric matrix with \(n^T A n=0\) for every \(n\) vanishes. Hence the action spans the full matrix algebra on each factor. Acting independently on the two factors of any nonzero form then spans all elementary forms. It follows that the vector is killed by every tensor product of two individual compressed entries. This is impossible for a nonzero vector, since the sums of the squares of the Hermitian entries are positive definite on both grades, and their tensor product is the sum of the squares of these tensor products. This finishes Theorem 2.

**Why the distinction matters.** In the abstract tensor setting of this part a grade-\((2,2)\) kernel really can persist at special frames. For example, take both spaces equal to \(\mathbb C^2\), zero dipoles and the same quadrupole polynomial
\[
 M_2(X)=xx^T-\tfrac13 |X|^2 I_2,\qquad x=(X_1,X_2)^T,\quad X\in\mathbb R^3.
\]
It is harmonic entrywise and at \(e_3\) equals \(-I_2/3\), so all first ranks are two. Take \(c_{22}=1\) and \(D=I\). At \(U=V=I\) the block entry with row \(ik\) and column \(jl\) is \(\partial_i\partial_j\partial_k\partial_l |X|^{-1}\) evaluated at \(\omega\), for \(i,j,k,l\in\{1,2\}\), since traces disappear. Full symmetry kills the antisymmetric line for every direction. At \(\omega=e_3\), expansion of \((1+|x|^2)^{-1/2}\) gives
\[
 3(\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk}).
\]
This is strictly positive on symmetric matrices, with form \(3(2\|Z\|^2+|\operatorname{tr}Z|^2)\) there in the Frobenius norm, so positivity on that complement persists on a spherical patch. This example concerns the abstract moments only. Part V §4 excludes a separate region of molecular attraction escaping to infinity at such alignments, which is the assertion needed for path connectivity.

### 7. Two consequences for the tail argument

First, when \(K\le5\), the union of the **strict electrostatic** sets \(\{F_{A,B}<0\}\) alone, over first nonzero moments of product states, is path connected. This follows directly from Lemma 2.1 and §3, which connected those sets by pairwise intersections or a single intervening product before using any dispersion.

Second, at fixed frames the set of directions where \(M\ge0\) but the restriction to the direct sum of all product grades containing a dipole is singular has spherical area zero. If that sum is empty there is no condition. Otherwise the set is semialgebraic, by principal minors and a determinant. By §6 it has empty interior. To see the measure conclusion directly, express the set in a stereographic chart by finitely many polynomial sign tests, discarding identically zero polynomials. Away from the zero sets of these polynomials, the tests are locally constant, so a set of empty interior lies in the union of their null sets. Nonzero polynomials have null zero sets by induction and Fubini. In particular for maximum ranks \((1,b)\) the entire positive semidefinite singular set has area zero. For maximum ranks \((2,2)\), a positive-area set of positive semidefinite singular directions contains directions with all lower diagonal blocks positive definite on their active spaces.

At fixed direction the set of frames with \(M\ge0\) singular has empty interior. Indeed, near \(\omega_0\) choose continuously a rotation \(R(\omega)\) taking \(\omega_0\) to \(\omega\) by the local frame construction of §2. The map \((\omega,U,V)\mapsto(\omega,R(\omega)U,R(\omega)V)\) is a homeomorphism over this neighborhood. If a nonempty open frame set at \(\omega_0\) had the stated singularity, the image of its product with the neighborhood would violate §6. This last assertion uses the covariance of (1) and the fact that the body-coordinate grade spaces in (6) do not depend on the pose.

## Part V. Two fixed fragments at the neutral threshold

We use the descent, spectral and angular lemmas in this proof. Fix internal shapes. Suppose the only minimizing division of the electrons at infinite separation is the neutral one, with sum energy \(e\). Write \(r\omega\) for the displacement of the reference nuclei, \(U,V\) for the orientations and \(t=1/r\). The angular space is \(M=S^2\times SO(3)^2\). We work in the parametrized space. Its paths map to actual configurations even if there are rotational stabilizers.

**Tail theorem.** All sufficiently distant points of \(\{E\le e\}\) can be joined in that sublevel to one another and to strict sublevel points at arbitrarily large distances, by finite paths. In fact all sufficiently distant points of \(\{E<e\}\) lie in one path component of the strict sublevel.

Use the uniform expansion
\[
 E=e+\lambda_{\min} J+O(t^7),\qquad
 J=\sum_{2\le a+b\le5}t^{a+b+1}H_{ab}-t^6 D
\]
from the spectral lemma. The matrix \(D\) is uniformly positive definite. Throughout \(a,b\ge1\). If there is a product of pure ground states whose first nonzero multipole ranks have sum greater than five (including an absent moment sequence), the product expectation in this expansion is strictly negative uniformly in all angles for small \(t\). The theorem then follows from connectedness of the full tail.

Otherwise let the maximum ranks of the two factors be \(m,n\), and \(K=m+n\le5\). For every product \(\psi\), let \(F_\psi\) be its leading electrostatic coefficient, a nonzero spherical harmonic of degree its rank sum for each fixed pair of frames. Each point in \(\{F_\psi<0\}\) gives a strict ray for sufficiently large \(r\). All these rays belong eventually to one component \(\mathcal C\) of \(\{E<e,\ r>R_0\}\), where \(R_0\) is fixed large enough for the estimates. Indeed the angular lemma connects the strict sets by finite chains of paths. Compact subpaths inside a strict set have uniform strict negativity of its coefficient, so can be traversed at sufficiently large finite radius. We call the union of all the other components the exceptional set. It is open, and its relative boundary in the tail has \(E=e\), by local path connectedness of open sets.

### 1. Translation estimates

Set \(v=e-E\) in the exceptional set and zero elsewhere in the tail. This defines a continuous nonnegative function. With \(U,V\) fixed, \(v\) is subharmonic as a function of the displacement. On its positive set it satisfies
\[
                  \Delta v\ge\kappa r^{-8}
\]
for some \(\kappa>0\), by the upper supports in the descent lemma, uniformly by compactness of the frames. At zeros the constant zero is a lower support. On any closed ball in the tail let \(h\) be the harmonic extension of the boundary values of \(v\), given by the positive Poisson kernel in Part II. Since \(h\ge0\), a positive maximum of \(v-h\) would be interior and have \(v>0\). A touching lower support of \(v\) minus \(h\) would then have a local maximum with strictly positive Laplacian, impossible. Thus \(v\le h\), giving the spherical mean inequality at the center. Integrating in the radius gives the ball mean inequality.

Suppose the exceptional set is unbounded. Put \(M_0(R)=\sup_{r\ge R}v\). Since \(v\to0\) uniformly, this positive maximum occurs on \(r=R\), by strict subharmonicity where positive. Also
\[
                         M_0(R)\ge \kappa R^{-6}/30.                    \tag{T1}
\]
Indeed for \(T>R\) use the radial barrier
\[
 b_T(r)=\kappa\left(\frac{r^{-6}}{30}-\frac{1}{5T^5r}
                             +\frac{1}{6T^6}\right)\quad (R\le r<T),
 \qquad b_T(r)=0\quad (r\ge T).
\]
It is nonnegative and continuously differentiable, with Laplacian \(\kappa r^{-8}\) inside \(T\) and zero outside. If (T1) fails choose \(T\) so that \(b_T(R)>M_0(R)\). Comparison yields \(v\le b_T\) outside \(R\), in contradiction with unbounded positivity. For example use a slightly smaller \(\kappa\) in the barrier, preserving the strict boundary inequality. Any positive maximum of \(v-b_T\) is attained at finite radius and violates the lower support bound, also at \(T\) where the smooth inner formula extended past \(T\) touches the barrier from above.

### 2. Maximum rank sum five

Choose a product attaining \(K=5\) and write \(F=F_\psi\). Choose \(\delta>0\) smaller than half the uniform lower bound of \(D\). The entire set \(F\le\delta\) gives strict rays with a common starting radius, by the expansion. Each such angular point connects within \(F<2\delta\) to \(F<0\). Indeed with frames fixed, a component of \(\{F<2\delta\}\) has a minimum there, which must be negative by \(\Delta_\omega F=-30F\) and the strong minimum principle around a zero minimum. One can use this slightly larger open set for the path, still with a uniform starting radius. Thus for sufficiently large \(r\), the exceptional set requires \(F>\delta\).

Choose \(p>6\) close enough to 6 that
\[
            (p(p-1)-30)\max_M |F| < p(p-1)\delta/2 .
\]
Then \(r^{-p}(F-\delta/2)\) is positive and superharmonic in the cone \(F>\delta\) at fixed frames. Compare \(v\) there with a sufficiently large uniform multiple of this function, beginning on a fixed sphere. The lateral boundary values of \(v\) vanish, and both functions tend uniformly to zero. This gives \(M_0(R)=O(R^{-p})\), contradicting (T1).

### 3. Lower rank sums and the angular support

Suppose \(K\le4\). Let \(M_*\) denote the limiting weighted matrix of the angular lemma. We use a different symbol from the angular manifold \(M\). Under the diagonal congruence multiplying the product grade \((i,j)\) by \(t^{-(i+j+1)/2}\), the matrix \(J\) converges to \(M_*\) with uniform error \(O(t^{1/2})\). This also holds after adding or subtracting a fixed multiple of \(t^7 I\). Indeed, all strictly positive electrostatic exponents \(a+b-(i+j+i'+j')/2\) are at least \(1/2\), the dispersion exponents are at least \(5-K\ge1\), and the shifted scalar error has exponents at least \(6-K\ge2\). Thus throughout the exceptional set, for sufficiently small \(t\),
\[
                   |\lambda_{\min} M_*|\le C t^{1/2}.                 \tag{T2}
\]
To be explicit, let \(T_t\) be the congruence operator just specified, and \(C_Et^7\) the expansion error bound. Choose \(C_*\) bounding the norm error of both \(T_t(J\pm C_Et^7 I)T_t\) from \(M_*\) divided by \(\sqrt t\), uniformly. If \(\lambda_{\min}M_*>C_*\sqrt t\), the minus choice is positive definite and \(E>e\). If \(\lambda_{\min}M_*<-C_*\sqrt t\), the plus choice has a negative direction at every \(0<s\le t\) with \(s\) replacing \(t\), so that the entire ray stays strict. By Part IV Theorem 2 its angular point joins a negative product direction by a path of negative least eigenvalue of \(M_*\) (the negative set is open in a manifold). On this compact path the negativity has a uniform margin. At sufficiently small \(s\) the same plus choice makes the path strict and its endpoint lies in \(\mathcal C\). This proves (T2) with constant \(C_*\).

There exist arbitrarily large \(R\) with \(M_0(R/2)\le128M_0(R)\). Otherwise doubling from a sufficiently large radius gives \(M_0(2^jR)<128^{-j}M_0(R)\) for \(j>0\), whereas (T1) gives a lower bound proportional to \(64^{-j}\). At such a good radius take a maximizing point on \(r=R\), keep its frames fixed and apply the ball mean inequality on the closed displacement ball of radius \(R/2\) about that point, with \(R/2>R_0\). If a fraction \(\theta\) of the ball has \(v\ge M_0(R)/2\), then
\[
 1\le128\theta+(1-\theta)/2,\qquad \theta\ge 1/255.
\]
This high-value set is compact, so its radial projection is measurable. Each solid angle contributes at most \(\int_{R/2}^{3R/2} r^2\,dr=13R^3/12\) in volume per unit area on the sphere. Thus the projected area is at least \((\pi R^3/6)/(255\cdot13R^3/12)>0\) independently of \(R\).

Take a sequence of these radii tending to infinity and pass to convergent maximizing frames. The limsup of the projected sets **after** this subselection has at least this area, since each tail union does and the sphere has finite area. At every direction of the limsup there are points with that very direction, \(r\in[R/2,3R/2]\), and positive \(v\) for infinitely many selected radii. By (T2) and continuity the limiting matrix at that direction and the limiting frames is positive semidefinite and singular.

For ranks \((1,b)\) or the reverse this is impossible by the fixed-frame result of the angular lemma. This leaves only \((2,2)\). At the limiting frames choose a direction from the limsup where all lower diagonal blocks on their active spaces are positive definite, again by that lemma. Along a subsequence there are points with this direction in the above balls, \(t\to0\), and
\[
                            v\ge c_0 t^6                              \tag{T3}
\]
with \(c_0=\kappa/(60\cdot 2^6)>0\), since \(v\ge\kappa R^{-6}/60\) and \(t=1/r\le2/R\). The strict lower-block inequalities persist in a neighborhood of the limiting angles. An empty block imposes no condition.

### 4. Excluding a component confined to exceptional frames

We exclude unbounded exceptional attraction concentrating at a special alignment. Part IV §6 allows a kernel of the limiting matrix at fixed frames. We need no assertion that such an algebraic kernel is impossible in isolation.

#### A fixed product neighborhood

Write \(Y=SO(3)\times SO(3)\), \(y=(U,V)\), with the product metric of Part III, Laplacian \(\Delta_y=\Delta_U+\Delta_V\) and Haar probability measure \(\mu\). Use the direction \(\omega_*\) selected in §3. Thus (T3) holds along a sequence \((\tau_i,\omega_*,y_i)\) with \(\tau_i\to0\), \(y_i\to y_*\). Here both maximal ranks are two. Write \(G_{ij}=V_i\otimes W_j\), \(Q_{22}=G_{22}\) and
\[
 B=G_{11}\oplus G_{12}\oplus G_{21}=Q_{22}^{\perp}.
\]
All are fixed body-coordinate spaces. In this case \(M_*\) is block diagonal by Part IV §4. Denote by \(A_{ij}\) the compression of \(H_{ij}\) to \(G_{ij}\). On each nonzero summand of \(B\), \(A_{ij}(\omega_*,y_*)>0\). Since \(M_*(\omega_*,y_*)\) is singular, \(G_{22}\ne0\) and \(A_{22}\) has a kernel there. By continuity and finite dimensionality there are an open spherical cap \(W\) about \(\omega_*\), a radius \(\rho>0\) smaller than the injectivity radius at \(y_*\), and \(\eta>0\) such that
\[
 A_{ij}\ge\eta I_{G_{ij}}\quad ((i,j)\ne(2,2))
 \quad\text{on }\overline W\times\overline B_\rho(y_*).
 \tag{V1}
\]
Indeed take half the smallest of the positive least eigenvalues and shrink the product neighborhood to have closure inside the region of these bounds. Omit zero spaces, taking any \(\eta>0\) if \(B=0\). Use concentric metric balls \(B_s=B_s(y_*)\) below. In particular every \(B_s\) with \(s>0\) contains all late \(y_i\). Fix the cap and ball **before** choosing times or iterating.

#### Differential inequality throughout the ball

Put \(\mathcal L=\Delta_y+6t\partial_t-18\). The multiplier on \(t^{a+b+1}H_{ab}\) is
\[
 6(a+b+1)-18-a(a+1)-b(b+1)
 =(a-2)(3-a)+(b-2)(3-b).
\]
Each summand on the right is \(-2\) at ranks 1 and 4, zero at 2 and 3. The time and constant terms on \(t^6D\) give \(6\cdot6-18=18\). Consequently
\[
 \mathcal L J=-2P_t-t^6(\Delta_yD+18D),\qquad
 P_t=2t^3H_{11}+t^4(H_{12}+H_{21})+t^5(H_{13}+H_{31})
                    +2t^6(H_{14}+H_{41}).
\]
Every term of \(P_t\) contains a dipole. A dipole entry kills grade two on its factor and, by Hermiticity, has range in grade one. Thus \(P_t\) vanishes on \(Q_{22}\) with no cross block to \(B\).

On \(B\) use the diagonal operator \(T_t|_{G_{ij}}=t^{-(i+j+1)/2}I\). In the displayed order of its summands one has
\[
 T_t(P_t|_B)T_t=
 \begin{pmatrix}
 2A_{11}+O(t)&O(t^{1/2})&O(t^{1/2})\\
 O(t^{1/2})&A_{12}+O(t)&0\\
 O(t^{1/2})&0&A_{21}+O(t)
 \end{pmatrix}.
\]
Indeed the three diagonal divisors are \(t^3,t^4,t^4\). On \(G_{12}\) only terms with the dipole on the first factor can contribute, starting at \(t^4H_{12}\), and on \(G_{21}\) the roles reverse. The first row's off-diagonal divisors are \(t^{7/2}\) and the \(t^3\) term vanishes there. A coupling between the mixed grades would require a dipole to connect different grades. Thus the operator norm error from the leading diagonal is at most \(C_P\sqrt t\) for \(0<t\le1\), uniformly on (V1). For instance \(C_P=9\sum_{ab}p_{ab}\sup_M\|H_{ab}\|\) works, where \(p_{ab}\) are the coefficients \(1\) or \(2\) in \(P_t\). Each term has at most nine compressed blocks of no larger norm, each remaining power at least \(1/2\). Choose \(t\) small enough that \(C_P\sqrt t\le\eta/2\). Inverting the congruence shows \(P_t\ge0\), also true when \(B=0\). From Part III, \(\Delta_yD\ge-8D\) and \(D\ge\delta_D I\) for some \(\delta_D>0\). Hence
\[
                     \mathcal L J\le-10\delta_D t^6 I.                 \tag{V2}
\]

With \(C_E\) as in §3, take \(C_1>C_E\), and on the whole angular space set
\[
 w(t,\omega,y)=
 \begin{cases}
 (-\lambda_{\min}J(t,\omega,y)-C_1t^7)_+ &\text{in the exceptional set},\\
 0 &\text{elsewhere}.
 \end{cases}
\]
On the exceptional set the expression before taking the positive part lies between \(v-(C_E+C_1)t^7\) and \(v-(C_1-C_E)t^7\). Thus \(0\le w\le v\), giving continuity across its relative boundary. Also \(w\le C_2t^3\) for \(t\le1\), taking \(C_2=\sum_{ab}\sup_M\|H_{ab}\|+\sup_M\|D\|\) over the terms of \(J\). Choose a common \(0<t_0<\min(1,1/R_0)\) so that the expansion, (T2), (V2) on (V1), and
\[
 24C_1t_0\le 5\delta_D,\qquad (C_E+C_1)t_0\le c_0/2
\]
all hold in their stated ranges for \(0<t\le t_0\). In particular \(w(\tau_i,\omega_*,y_i)\ge c_0\tau_i^6/2\) for all late \(i\).

Fix **any** \(\omega\in W\) and **any** positive point of \(w\) with \(0<t<t_0,\ y\in B_\rho\). The point is in the open exceptional set, so in a full neighborhood at this direction the exceptional formula applies. Choose a unit ground eigenvector \(z\) of \(J\) at this point and keep it fixed. The Rayleigh inequality gives the smooth lower support
\[
 h(s,y')=-\langle z,J(s,\omega,y')z\rangle-C_1s^7\le w(s,\omega,y')
\]
with equality at \((t,y)\). There \(\mathcal Lh\ge 10\delta_D t^6-(42-18)C_1t^7\ge5\delta_D t^6>0\) by (V2). At every zero the constant zero is a lower support with \(\mathcal L0=0\). This argument imposes no size condition on \(v\) and no simplicity or grade restriction on \(z\). In particular it works away from the sequence (T3), including on all intermediate balls used below.

#### Frame volume, uniformly over the entire sphere

Let \(p=\dim G\), fix a reference direction \(\omega_0\) and put \(A(y)=M_*(\omega_0,y)\), \(d=\max_Y\operatorname{rank} A\). Part IV §7 implies \(d\ge1\), since the zero matrix would be singular positive semidefinite everywhere. Use the real analytic coefficient
\[
 P(y)=[s^{p-d}]\det(sI+A(y)).
\]
This is the sum of the principal \(d\)-minors. It vanishes at rank below \(d\) and at rank \(d\) equals the product of all nonzero eigenvalues. In particular it is not identically zero. With \(H=\max(1,\sup_Y\|A\|)\) we claim
\[
                 |P(y)|\le H^{d-1}|\lambda_{\min} A(y)|.              \tag{V3}
\]
Only points of maximal rank need consideration. There a nonzero least eigenvalue is among the factors. If the least eigenvalue were zero, \(d<p\) and all \(d\) nonzero eigenvalues would be positive. They would remain positive nearby and the rank could never exceed \(d\), giving an open set of singular positive semidefinite matrices, contrary to Part IV §7. This proves (V3) even when the full determinant is identically zero.

Here is an explicit power estimate. Cover \(Y\) by finitely many translates of products of bounded rotation charts, using for each factor near the identity
\[
 R(x)=\frac{(1-|x|^2)I+2xx^T+2[x]_\times}{1+|x|^2},
 \qquad [x]_\times u=x\times u .
\]
This is rotation about \(x\) through \(2\arctan |x|\) for \(x\ne0\), with differential \(2[x]_\times\) at zero. Use small boxes with closure in the charts, so the volume densities are bounded. Every entry of \(A\) has degree at most two in each frame separately, by the surviving blocks of Part IV §4. In chart variables \(x,z\in\mathbb R^3\), multiplication by \((1+|x|^2)^2(1+|z|^2)^2\) gives entries of total degree at most eight. Thus
\[
 P=\frac{p_0(x,z)}{(1+|x|^2)^{2d}(1+|z|^2)^{2d}},
 \qquad \deg p_0\le8d.
\]
The numerator is a nonzero real polynomial on every chart, by analytic continuation on the connected group. On a fixed box \(|P|\le h\) implies \(|p_0|\le C h\) with \(C\) the maximum denominator. A nonzero constant numerator gives no such points for small \(h\). Otherwise let \(j=\deg p_0\ge1\) and choose a unit direction where its degree-\(j\) homogeneous part has value \(a\ne0\). On **every** parallel line parametrized by arclength the leading coefficient is \(a\). Factoring over \(\mathbb C\), a value of modulus at most \(Ch\) requires distance at most \((Ch/|a|)^{1/j}\) to one of the \(j\) roots. The real length is at most \(2j(Ch/|a|)^{1/j}\). Integrating over the bounded transverse projection and summing the boxes gives
\[
                  \mu\{|P|\le h\}\le C' h^{1/(8d)}\quad(0<h\le1),
\]
increasing the constant for \(h\) bounded away from zero.

For every \(\omega\in S^2\) choose any \(R\in SO(3)\) with \(R\omega_0=\omega\). Rotation covariance in body coordinates gives the exact identity
\[
 M_*(\omega,RU,RV)=M_*(\omega_0,U,V).
\]
The map \(y\mapsto(RU,RV)\) preserves \(\mu\). Hence the frame distributions of the least eigenvalue at all directions coincide. By (T2), positivity of \(w\) requires \(|\lambda_{\min} M_*|\le C_* t^{1/2}\) with the same \(C_*\) in all angles. Applying (V3) and the preceding estimate at the reference direction yields
\[
 \sup_{\omega\in S^2}\mu\{y:w(t,\omega,y)>0\}\le C_V t^\beta,\qquad
                 \beta=\frac1{16d},\quad 0<t<t_0.                    \tag{V4}
\]
Indeed one may take \(C_V=\max(1,C') (H^{d-1} C_*)^{1/(8d)}\) with \(C_*>0\), using \(\mu(Y)=1\) when \(H^{d-1} C_*\sqrt t>1\). Neither the exceptional set nor a chosen ball needs to be rotation invariant. Only the containing eigenvalue set was rotated.

#### Heat evolution with the required normalization

We give the heat estimates used in the comparison. Write \(H_s^Y=\exp(s\Delta_y)\). For continuous data \(g\), this is a positive supremum norm contraction, continuous down to \(s=0\), solving the heat equation for \(s>0\), with
\[
 \|H_s^Y g\|_{\sup}\le C_H s^{-3}\int_Y |g|\,d\mu,\qquad 0<s\le1.        \tag{V5}
\]
Here are details deriving these facts. The unit quaternions \(q\) act on imaginary quaternions by \(u\mapsto quq^{-1}\). The element \(\cos(\theta/2)+n\sin(\theta/2)\) for an imaginary unit \(n\) rotates about \(n\) through \(\theta\), by quaternion multiplication. This gives all rotations with kernel \(\{\pm1\}\). The three unit rotation fields lift to mutually orthogonal fields of length \(1/2\) on the unit three-sphere, with great-circle integral curves. Thus the lifted Laplacian is one quarter of the round Laplacian, on even functions with normalized spherical measure (its pushforward is Haar probability).

In four variables the restrictions of harmonic homogeneous polynomials of degree \(k\) have round eigenvalue \(-k(k+2)\) by the polar Laplacian. Their dimension is \(\binom{k+3}{3}-\binom{k+1}{3}=(k+1)^2\) by harmonic decomposition, with the second term zero for \(k<2\). Indeed for the inner product making monomials \(x^\nu\) orthogonal with squared norm \(\nu!\), the adjoint of multiplication by \(|x|^2\) is the ordinary Laplacian. This gives the orthogonal splitting into harmonics and \(|x|^2\) times polynomials of degree \(k-2\), and iteration gives all restrictions. The even degrees \(k=2j\) suffice. Finite sums of products of such restrictions are uniformly dense in continuous functions on \(Y\). For example, on each sphere average against the normalized kernel \((q\cdot q')^{2n}\). Its mass outside any fixed pair of antipodal caps tends uniformly to zero, by comparing with smaller caps where the absolute inner product is strictly larger. The two successive averages are even polynomials converging uniformly to the given separately even function.

On one factor the degree \(2j\) projection has a kernel of diagonal value \((2j+1)^2\) by rotation invariance and integration of its diagonal. Its absolute value everywhere is bounded by this number by Cauchy–Schwarz in an orthonormal basis. Indeed for a basis \((\phi_i)\) the kernel is \(\sum_i\phi_i(U)\overline{\phi_i(U')}\), and its diagonal is the squared norm of the evaluation vector. Weight the projections by \(e^{-s j(j+1)}\) and take the product on \(Y\). The bound for one sum is
\[
 \sum_{j\ge0}(2j+1)^2e^{-s j(j+1)}
 \le 1+9\int_0^{∞}(x+1)^2 e^{-s x^2}\,dx\le C s^{-3/2}
\]
for \(s\le1\), using \([j-1,j]\) for each \(j\ge1\) and substituting \(x=u/\sqrt s\). Squaring proves (V5), with \(C_H=(1+9\int_0^{∞}(u+1)^2 e^{-u^2}\,du)^2\). On data with a finite harmonic expansion the evolution solves the heat equation and preserves constants. Positivity and contraction follow by the maximum test on the compact group, subtracting \(\epsilon s\) to exclude an increasing maximum and applying the same argument to the negative. Uniform density therefore gives these properties and continuity at zero for general continuous data. The series solves the equation classically for \(s>0\). Indeed each rotation field preserves each degree and has operator norm in mean square at most \(\sqrt{j(j+1)}\) there by integration by parts and the sum-of-squares identity. Each spatial or time differentiation thus costs only polynomial factors in the two degrees in the projection kernel bound, absorbed by the exponential weights away from zero.

For smooth \(b\) and integer \(q\ge1\), integration by parts in the projections gives \(\partial_s H_s^Y b=H_s^Y\Delta_y b\). Integrating repeatedly from zero using continuity and contraction gives
\[
 \left\|H_s^Y b-\sum_{k=0}^{q-1}\frac{s^k}{k!}\Delta_y^k b\right\|_{\sup}
              \le \frac{s^q}{q!}\|\Delta_y^q b\|_{\sup}.             \tag{V6}
\]

#### The comparison cylinder and (T4)

Fix \(\omega\in W\) for this entire comparison. Choose \(0<a<b<c'<\rho\) and use a smooth \(0\le\chi\le1\) equal to one on \(\overline B_b\), supported in \(B_{c'}\). Choose a smooth \(0\le b_0\le1\) on \(Y\) equal to zero near \(\overline B_a\) and one near \(\partial B_b\). These cutoffs can be made with the squared distance inside the normal ball and constant extensions. Fix \(0<l\le l_0\le1\), where \(l_0\|\Delta_y b_0\|_{\sup}\le1/2\). Require \(t>0\) and \(t'=t e^{6l}<t_0\). The closed comparison cylinder in the variables \((\sigma,U,V)\) is
\[
 [0,l]\times\overline B_b,\qquad
 B_b=\{(U,V):\operatorname{dist}_Y((U,V),y_*)<b\}.
\]
With backwards heat time, the data faces are \(\{l\}\times\overline B_b\) and \([0,l]\times\partial B_b\), including the rim. The face \(\{0\}\times B_b\) is where we seek a bound. There are no prescribed values there, no direction boundary, and no internal boundary at the edge of the exceptional set.

Put \(s=t e^{6\sigma}\) and \(f(\sigma,y)=e^{-18\sigma}w(s,\omega,y)\). Throughout the cylinder \(0<s\le t'<t_0\), the frame lies inside \(B_\rho\), and
\[
 0\le f\le e^{-18\sigma}C_2(t e^{6\sigma})^3=C_2t^3.
\]
For each lower support \(h\) constructed above, \(e^{-18\sigma}h(s,y)\) is a lower support of \(f\) at the corresponding point and
\[
 (\partial_\sigma+\Delta_y)(e^{-18\sigma}h(s,y))
   =e^{-18\sigma}(\Delta_y+6s\partial_s-18)h(s,y)\ge0
\]
at contact. Define the comparison function using heat evolution on all of \(Y\) by
\[
 g=e^{-18l}\chi\, w(t',\omega,\cdot),\qquad
 F(\sigma,y)=H^Y_{l-\sigma}g(y)+2C_2t^3 H^Y_{l-\sigma} b_0(y).
\]
It solves \((\partial_\sigma+\Delta_y)F=0\) for \(\sigma<l\). At the terminal face its values are exactly \(f(l,y)+2C_2t^3 b_0(y)\ge f(l,y)\). On the lateral face (V6) with \(q=1\) gives \(H^Y_{l-\sigma} b_0\ge1-l\|\Delta_y b_0\|_{\sup}\ge1/2\), so \(F\ge C_2t^3\ge f\) by positivity. To see comparison, put \(F_\epsilon=F+\epsilon(1+l-\sigma)\). A positive maximum of \(f-F_\epsilon\) would occur at \(y\in B_b\), \(0\le\sigma<l\). Replacing \(f\) by its touching lower support preserves a local maximum there. The spatial Laplacian of this difference is nonpositive and its time derivative is zero in the interior or nonpositive from the right at zero. Their sum, however, is at least \(\epsilon\). Letting \(\epsilon\downarrow0\) gives \(f\le F\).

At \(\sigma=0,\ y\in\overline B_a\), every \(\Delta_y^k b_0(y)\) vanishes, including \(k=0\). By (V6) the second term of \(F(0,y)\) costs at most \(2C_2t^3 l^q\|\Delta_y^q b_0\|_{\sup}/q!\). For the first use (V5), the support of \(\chi\) and (V4). With \(W_s(u)=\sup_{y\in\overline B_s} w(u,\omega,y)\), we obtain
\[
 \begin{aligned}
 W_a(t)&\le C_H l^{-3}e^{-18l} C_V(t')^\beta W_{c'}(t')
           +\frac{2C_2}{q!}\|\Delta_y^q b_0\|_{\sup} l^q t^3\\
 &\le A l^{-3}t^\beta W_{c'}(t e^{6l})+B_q l^q t^3,
 \end{aligned}                                                        \tag{T4}
\]
where \(A=C_H C_V e^{6\beta}\) suffices since \(e^{-18l}(t')^\beta=e^{(6\beta-18)l}t^\beta\le e^{6\beta}t^\beta\), and \(B_q=2C_2\|\Delta_y^q b_0\|_{\sup}/q!\). The constants are independent of \(t,l,\omega\) for the fixed radii. The power \(q\) is arbitrary and is unrelated to electron counts.

#### Finite iteration

Now let \(m\) count steps and take \(m=128d,\ q=384d\). Fix radii \(a_j=\rho/4+j\rho/(2m)\), \(0\le j\le m\). For step \(j<m\) use \(a=a_j,\ b=(a_j+a_{j+1})/2,\ c'=a_{j+1}\). Take the minimum of the finitely many positive \(l_0\)'s and the maximum of the \(B_q\)'s. Set
\[
 l=t^{\beta/6},\qquad t_j=t e^{6jl},\qquad X_j=W_{a_j}(t_j).
\]
Use this same \(l\) at every step. For all sufficiently small \(t\), \(l\le l_0,\ 6ml\le\log 2,\ 2t<t_0\), so \(t\le t_j\le2t\) and every cylinder is admissible. In (T4)
\[
 l^{-3} t_j^\beta\le 2^\beta t^{\beta-3\beta/6}=2^\beta t^{\beta/2},
 \qquad l^q t_j^3\le8t^{3+q\beta/6}.
\]
With \(D_0=2^\beta A,\ D_1=8\max B_q\) this yields
\[
 X_j\le D_0 t^{\beta/2} X_{j+1}+D_1t^{3+q\beta/6},
 \qquad X_m\le 8C_2t^3.
\]
Further require \(D_0t^{\beta/2}\le1/2\). Substitution gives
\[
 X_0\le 8C_2D_0^m t^{3+m\beta/2}
       +D_1t^{3+q\beta/6}\sum_{j=0}^{m-1}(D_0t^{\beta/2})^j
 \le (8C_2D_0^m+2D_1)t^7,
\]
because \(3+m\beta/2=3+128d/(32d)=7\) and \(3+q\beta/6=3+384d/(96d)=7\). All constants were fixed before taking \(t\) small. At \(\omega=\omega_*,\ t=\tau_i\) one has \(y_i\in B_{a_0}\) eventually and \(X_0\ge c_0\tau_i^6/2\). Division by \(\tau_i^6\) gives \(c_0/2\le (8C_2D_0^m+2D_1)\tau_i\to0\), a contradiction.

Thus the exceptional set is bounded in every case. A point with \(E=e\) sufficiently far out has a short descending segment by the descent lemma. It can stay far enough out to end in \(\mathcal C\). This proves the tail theorem.

## Part VI. Connecting pair contacts in a dissociation stratum

### Setting and conclusion

Consider a limit of \(k\ge 2\) separated groups, each with a fixed finite collision-free internal configuration, a designated nucleus as center, and positive total nuclear charge \(Z_i\). Allow independent proper rotations of the groups. The electronic model and energies are those of Part II. Put \(N=\sum_i Z_i\), and denote the isolated energies including nuclear repulsion by \(e_i(m)\). Suppose
\[
             \min_{\sum m_i=N}\sum_i e_i(m_i)=c .
\]
An **optimal allocation** is any minimizing tuple of counts. Write \(q_i=Z_i-m_i\) for its charges. An allocation is neutral if every \(q_i\) vanishes and ionic otherwise. In either case \(\sum q_i=0\).

Use the compactification by all nuclear displacement vectors, with a single point at infinity for each vector. In particular, when one group recedes from all others, every relative displacement between it and those others tends to the point at infinity, regardless of direction. At any stratum the energy is the minimum sum over counts for the finite groups there. Assume a locally constant label is already defined on the sublevel of energy at most \(c\) with **at most \(k-1\) groups**. A contact is a configuration with just one pair of the original groups at finite relative displacement, and all other relative center distances infinite. Its radius is the finite center distance. We prove that all sublevel contacts of sufficiently large radius have one label, independent of the pair, directions, rotations, and electronic counts.

We use the two-body tail theorem in Part V. For a pair with total electron count \(Z_i+Z_j\) and uniquely minimizing neutral allocation at separation infinity, it gives that all sufficiently distant placements of the two given shapes with pair energy at most \(e_i(Z_i)+e_j(Z_j)\) are connected by finite sublevel paths, allowing rotations. It also suffices that every locally constant label on that finite sublevel is the same at all such placements. We only invoke this input when the fully neutral allocation of the \(k\) groups is optimal. All other contacts will be handled without this input.

A path in the proof can have other, mutually separated, groups at infinity throughout. The variational upper bound on the energy then uses the indicated electron counts on those groups and the remaining count on the joined groups. Moving a previously separated group in from arbitrarily large distances is continuous at the initial contact by the displacement topology, and conversely for sending a group out. Every intermediate configuration has at least one pair at finite distance. The arguments never use a label at the initial \(k\)-group limit. In particular, when sending a distance to infinity with another fixed, the limiting contact inherits the labels of any sequence converging to it in the indicated sublevel by local constancy.

### 1. Energy estimates for a fixed allocation

All occupied groups of an optimal allocation have strictly positive binding of the last electron. Indeed put \(b_M=\min_{\sum m_i=M}\sum_i e_i(m_i)\). Adding one electron to a positive group in a minimizing \(N-1\) allocation strictly lowers its energy by Zhislin's theorem, so \(b_{N-1}>c\). This implies the assertion and also a useful uniform version. For any nonempty subset \(I\), put \(m=\sum_{i\in I}m_i\) for the restriction of an optimal allocation, and \(b_I(l)=\min_{\sum_{i\in I} n_i=l}\sum_{i\in I}e_i(n_i)\). Then
\[
 b_I(m)=\sum_{i\in I} e_i(m_i),\qquad
 b_I(m-1)-b_I(m)\ge b_{N-1}-c>0\quad(m>0).
\]
The first equality follows by replacing the counts in \(I\), and the inequality by keeping the complementary counts fixed. The same lower gap, up to a factor of two, holds between the \(m-1\) and \(m\) energy bottoms of the finite molecule made of those groups at all sufficiently large mutual distances. This follows from cluster convergence for both electron numbers, uniformly by compactness of the rotations and subsequence extraction. Thus ground states exist for the occupied finite molecule by the ionization threshold theorem. The distance-to-nearest-nucleus estimates in Part II give uniform exponential localization of their mass and kinetic energy, including as the groups separate. Bare groups have no electronic variables.

If the centers in \(I\) have pair distances \(d_{ij}\) and \(d=\min d_{ij}\) is large, a trial with the chosen isolated counts bounds the joined energy by
\[
        \sum_{i\in I} e_i(m_i)+\sum_{i<j\in I}\frac{q_iq_j}{d_{ij}}
                       +O(d^{-2}).                                      \tag{1}
\]
Indeed cut off the electrons of each isolated ground state inside a ball of radius \(d/5\) about its center, with a smooth transition starting at \(d/10\), and normalize. The cost is exponentially small by the multiplier identity and localization. Antisymmetrization across the disjoint balls leaves the product expectation unchanged after normalization. For any pair of particles in different groups the difference between the kernel and the center monopole kernel is bounded by a constant times the sum of the internal offsets divided by \(d_{ij}^2\), by the mean value theorem. The offset first moments are uniformly bounded. These estimates justify (1) uniformly in rotations and in ratios of distances. The same construction applies independently to several disjoint finite collections at infinite mutual distance.

We also record a lower bound for a pair \(i,j\) at distance \(d\), with prescribed total count \(m\) as above. Write \(E_{ij}(m)\) for its finite energy at the placement under consideration. Then
\[
 E_{ij}(m)\ \ge\
 b_{\{i,j\}}(m)+\frac{1}{d}
   \min_{\substack{n_i+n_j=m\\e_i(n_i)+e_j(n_j)=b_{\{i,j\}}(m)}}
       (Z_i-n_i)(Z_j-n_j)-O(d^{-2}).                                    \tag{2}
\]
For \(m=0\) this follows from the nuclear interaction. For \(m>0\) partition a normalized ground state by smooth quadratic cutoffs around the two centers as above and their exterior, one partition for each electron. The localization cost is \(O(d^{-2})\). The exterior terms have exponentially small mass by the preceding gap argument, and their energy contribution is bounded below by a fixed negative constant times their mass by the uniform kinetic form bound. On all other pieces retain the internal energies as lower bounds times the piece masses, using antisymmetry within each group of assigned variables. The cross terms can be replaced by the count monopoles with **summed** expectation error \(O(d^{-2})\). On each assigned ball the corresponding internal offsets have bounded first moments in the unnormalized pieces by nearest-nucleus localization. The finite number of nonminimal count sums have a positive gap from the minimum whenever present, so for large \(d\) they cannot minimize the sum with the monopole added. This proves (2). The argument for the lower bound applies to any fixed number of groups, with the sum of count monopoles in place of the single term.

Now take any sublevel contact \(ij\) at large \(d\). Choose counts attaining its energy, including a joint count \(m\) on \(ij\). For sufficiently large \(d\) the spectators and this count must be compatible with some optimal allocation at infinity. Otherwise the positive gap of a nonminimal limiting count sum and uniform cluster convergence contradict the sublevel condition. Thus
\[
                       E_{ij}(m)\le b_{\{i,j\}}(m).                       \tag{3}
\]
By (2) some compatible optimal allocation satisfies \(q_iq_j\le0\). Fix one, preferring a strictly negative product if available. All thresholds here and below may be chosen simultaneously for the finitely many subsets and count tuples.

### 2. All strictly opposite pairs share one label

Call \(ij\) an opposite pair if \(q_iq_j<0\) for **some** optimal allocation. By (1) all its contacts at sufficiently large radius lie strictly below \(c\), with arbitrary rotations and displacement directions. The parameter space of such contacts is connected, by connectedness of the radius interval, sphere and rotation groups. Thus each opposite pair has one label, also independent of any witnessing allocation.

First fix one ionic allocation. Disjoint opposite pairs give equal labels. Place both at large distances within their respective pairs, keeping the pairs separated from each other at infinity. Introduce one pair starting with its distance infinite, then send the other pair out. At every stage (1) supplies strict attraction on each finite pair.

For pairs \(ij,il\) with common center \(i\) of maximal absolute charge, write \(a=|q_i|,\ b=|q_j|,\ f=|q_l|\). Place the other two centers on opposite rays from \(i\), at distances \(r,s\). Their monopole sum is
\[
                     -ab/r-af/s+bf/(r+s).
\]
For \(r\le s\) the repulsion is bounded by \(af/s\), since \(b\le a\), and for \(s\le r\) by \(ab/r\), since \(f\le a\). Thus the sum is at most \(-\min(ab,af)/\min(r,s)\). This dominates the error in (1) when both distances are sufficiently large. Bring \(l\) in with \(r\) fixed and then send \(j\) out with \(s\) fixed. It follows that all opposite pairs through \(i\) share a label. If only one ion has the sign opposite to \(i\), it has magnitude equal to the sum of the magnitudes on the other side, so one can choose that single ion as the maximal center instead. Otherwise each opposite pair missing \(i\) is disjoint from some opposite pair through \(i\), which proves the claim within the allocation.

Consider next two ionic optima \(q,q'\). Unless they share an opposite pair, there is, after interchanging them if necessary, a pair \(ij\) with
\[
                       q_i q_j<0,\qquad q'_i q'_j=0 .
\]
In fact if every \(q\)-opposite pair has strictly positive \(q'\)-product, all indices in the support of \(q\) have the same nonzero \(q'\)-sign, because the bipartite graph of opposite signs is connected. An index with the other \(q'\)-sign exists outside that support. Pairing it with an index inside the support proves the assertion with roles interchanged.

If \(q'_i=q'_j=0\), choose a \(q'\)-opposite pair disjoint from \(ij\). Put both pairs at the same large radius \(d\) and keep them at infinite mutual distance. Starting with \(ij\) fixed at \(d\), bring the second pair to radius \(d\) using \(q\) while its radius is \(\ge Kd\), for a sufficiently large fixed \(K\). Here its possible repulsion is bounded by a constant divided by \(Kd\), dominated by the \(ij\) attraction. For radii between \(d\) and \(Kd\), use \(q'\), for which \(ij\) costs at most \(O(d^{-2})\) and the second pair gains at least a constant times \(1/(Kd)\) up to that error. Send \(ij\) out with the second pair held fixed, still using \(q'\).

If only \(q'_j=0\), choose \(l\) with \(q'_i q'_l<0\). Put \(j,l\) on opposite rays at distances \(d,s\) from \(i\). Bring \(s\) down to \(d\), again using \(q\) for \(s\ge Kd\) and \(q'\) for \(d\le s\le Kd\). For \(q\) the two terms involving \(l\) have absolute sum at most a constant divided by \(s\), and for \(q'\) the only nonzero term is \(q'_i q'_l/s\). Estimate (1) therefore gives strict sublevel throughout for sufficiently large \(K\), then sufficiently large \(d\). Send \(j\) out, still using \(q'\). The case \(q'_i=0\) follows by relabeling. These are upper bounds on the same energy function and no continuity of an electronic allocation is required.

### 3. Contacts involving a neutral group

Return to (3). If \(q_iq_j<0\), §2 applies immediately. Suppose \(q_i\ne0\), \(q_j=0\). Some spectator \(l\) has \(q_iq_l<0\). At the given contact put \(i\) at the origin, \(j\) at \(d e\), and introduce \(l\) at \(-S e\), where \(e\) is unit. Bring \(S\) from arbitrarily large values down to \(d^{3/2}\).

For this first part use the **actual** joint ground state of \(ij\) with count \(m\), and the state on \(l\) in the chosen allocation. The joint charge of \(ij\) is \(q_i\). A product trial for the triple gives
\[
        E_{ijl}(m+m_l)
        \le E_{ij}(m)+e_l(m_l)+q_i q_l/S
                          +O\big((1+d)/S^2\big)+O(\exp(-\beta S)).         \tag{4}
\]
Indeed for \(S\ge d^{3/2}\) and \(d\) large both groups \(i,j\) are well inside the ball of radius \(S/10\) about the origin. Cut off their joint state inside radius \(S/5\), and similarly the \(l\) state about its own center. The uniform nearest-nucleus estimate gives the indicated exponential cost and a first moment \(O(1+d)\) about the origin. The same mean value estimate as in (1) proves (4). Together with (3) this keeps the energy strictly below \(c\) for every finite \(S\) on this part of the path.

Hold \(S=d^{3/2}\) fixed and increase the distance of \(j\) to infinity along its ray. Now use separate fragment trials in (1). Only the \(il\) monopole is nonzero, its gain has order \(d^{-3/2}\) and the error is uniformly \(O(d^{-2})\). The path ends at an opposite pair. This also handles the case with \(i,j\) interchanged.

If \(q_i=q_j=0\) and the spectator allocation is ionic, choose a spectator opposite pair \(l,m'\). Introduce that pair at large radius with infinite separation from \(ij\), using the exact energy in (3) for \(ij\). Its strict attraction pays for the motion. Stop at the same radius \(d\) as \(ij\) and send \(ij\) out, now using (1) on each pair. The cost for \(ij\) is at most \(O(d^{-2})\), dominated by the attraction on \(l,m'\). Thus every contact classified so far has the label of §2.

### 4. Neutral contacts, including ties at dissociation

It remains to handle the case where the fully neutral tuple is optimal. For every pair \(ij\) let a **neutral contact** mean that the joint count \(Z_i+Z_j\) on the finite pair achieves energy at most \(e_i(Z_i)+e_j(Z_j)\). Neutral spectators then witness the sublevel condition. Each pair has a single neutral-contact label for all sufficiently large radii. Indeed if the neutral allocation of this isolated pair is tied with an ionic one, its ionic split is strictly opposite and §2 applies. Otherwise use the two-body input at the start, restricting the label to the finite pair with the other groups at infinity. The other rotations can be varied independently. Strict neutral contacts at fixed frames exist at arbitrarily large radii by the two-group argument in Part II, “Reaching a contact sphere”. That argument needs only a moving fragment occupied in all optimal allocations for the isolated pair, and one can always choose the largest first binding.

We show that the neutral-contact labels of the three pairs in any triple agree. The triple, with the neutral count and all other groups left neutral at infinity, has a minimizing neutral tuple at infinity. This follows by optimality for the full system. The tuple may be tied with other allocations. We first verify a slight extension of the descent statement for such a triple.

**Moving any member of a neutral-optimal triple.** At fixed internal shapes and their rotations, the two conclusions of Part II apply with *any* one of the three groups chosen to move. The thresholds may depend on those shapes. The gap argument there is unchanged. We give the additional cases in its proof of strict superharmonicity. Write \(A\) for the moving group, \(d\) for its nearest center distance. Along a sequence with all three distances diverging, pass to subsequences fixing the limits of scaled center displacements relative to \(A\), and of the masses of the finitely many labelled electron assignments. An assignment of positive limiting mass gives the nonzero local limit in a bounded product box used in that proof.

If any such assignment occupies \(A\), the proof there applies verbatim. If \(A\) is bare but a neighbor at bounded scaled distance is occupied, vary an electron assigned to that neighbor. On the chosen box its contribution to the derivative of the cross potential under translation of \(A\) comes solely from its interaction with the nuclei of \(A\). Differentiating this force in the electron coordinate yields, up to sign, after multiplication by \(d^3\), the limit \(Z_A D^2|y|^{-1}\) at a nonzero scaled displacement \(y\), which has a nonzero entry. The Taylor and variance argument of that proof therefore works with order one. All other kinetic and potential estimates there hold unchanged.

The sole remaining possibility is that in **every** positive limiting mass assignment both \(A\) and all bounded-scaled-distance neighbors are bare. There can then be just one such neighbor \(B\), since the triple has electrons. Both distances to the third group are much larger than \(d\). Apply the localization calculation of (2) to the triple at minimum distance \(d\), retaining the assignment weights rather than minimizing the monopole. Every internal count sum is at least the triple limiting energy \(e\), and exterior mass is exponentially small. The assignment weights with \(A,B\) bare sum to \(1-o(1)\), by the assumption and finiteness of the assignments. One may take the assignments in the local-limit step with these very cutoffs, since the uniform nearest-nucleus tail estimates then also recover a bounded product box of positive limiting mass. Hence the lower bound is
\[
                         e+ Z_A Z_B/d+o(d^{-1}).
\]
But the neutral tuple in (1) gives \(e+O(d^{-2})\), a contradiction. This exhausts all cases, proving the strict support property for any moving member. The subsequent exterior comparison and contact-sphere argument in Part II only use that property and the neutral total electron number, so also apply.

**Triangle argument.** Fix a triple \(i,j,l\). Start with a sequence of strict neutral contacts \(ij\) of radii tending to infinity, choosing fixed internal frames for \(i,j\), as allowed by the tail argument in Part II. Fix the frame of \(l\) as well. Bring \(l\) in from infinity to a sufficiently far finite position while preserving strict sublevel for the triple with its neutral count. This is possible for each contact separately because the split limit \(ij\) plus \(l\) is at most the strict value obtained from their chosen counts. Keep the \(ij\) placement fixed. By the preceding moving-member argument, take \(l\) to a fixed large contact radius \(R\) about one of \(i,j\), staying below the triple limiting energy. Choose \(R\) above the descent threshold and all contact thresholds of §§1–4. The \(ij\) distances eventually exceed \(2R\).

After passing to a subsequence the contacted member is fixed, say \(i\), and the displacement of \(l\) from \(i\) converges on its radius-\(R\) sphere. The resulting limit has just \(il\) finite and has energy at most \(c\) by cluster convergence. All these paths and the limit are in the region where the label has already been defined. Consequently the neutral-contact label of \(ij\) equals that of this landing. By §§1–3 and the first paragraph of §4 the landing is either a neutral contact of \(il\), or has the common ionic label. This dichotomy can also be applied within the triple alone, by taking the limiting allocation for the triple with all outside spectators fixed neutral.

If the isolated triple has no ionic optimum, every landing is a neutral contact. Repeating for each starting pair shows that among the three labels every one agrees with at least one of the other two. Three objects with this property all have the same label.

If the triple has an ionic optimum, at least one of its pairs is opposite, so its neutral-contact label is the ionic label. If all three charges are nonzero, at least two pairs are opposite. Starting with the remaining pair, either possible landing has the ionic label, proving the claim in this case. If some ionic optimum has exactly two charged groups, their pair is opposite and the third is neutral. For a neutral contact involving this third group and one of the charged groups, the joint count used by the neutral contact can differ from that used by the ionic optimum. We address this case next.

### 5. The triple with a tied two-ion allocation

Call the ions \(A,C\) and the remaining neutral group \(B\). We connect the neutral-contact label of \(AB\) to that of \(AC\) by a trial bound. Exchanging \(A,C\) then handles \(BC\). The necessary initial gain is at least a fixed multiple of \(d^{-6}\), where \(d\) is the \(AB\) separation. We establish it directly with no simplicity assumption.

**A localized attractive pair.** Fix any normalized neutral isolated ground states of \(A,B\), cut off and normalized as in (1), now inside radii \(d/8\), and write the resulting states as \(\psi_i\) for \(i=A,B\). Their product is \(\psi\), and \(H_0\) denotes the sum of internal Hamiltonians. Work in labelled disjoint supports, antisymmetrizing at the end as in (1). Write \(V\) for the sum of all cross potentials and \(e_{AB}=e_A(Z_A)+e_B(Z_B)\). At each large radius \(d\), choose a unit vector \(e\) from \(A\) to \(B\) with \(\langle\psi,V\psi\rangle\le0\). Indeed the angular average is zero by the spherical shell formula and separate neutrality.

In each group let \(D_i\) be the vector of dipole multiplication operators, the sum of all particle charges times their internal positions, including the nuclei. Let \(M_i\) be its real covariance matrix in \(\psi_i\). The uncut covariances are positive definite, since each group contains an electron and any fixed nontrivial scalar projection of its dipole has level sets of Lebesgue measure zero in electronic position space. By exponential localization the cut covariances converge to them, so their inverses are uniformly bounded. Set
\[
 \chi_i=((M_i^{-1}e)\cdot(D_i-\langle D_i\rangle_{\psi_i}))\psi_i,\qquad
 \chi=\chi_A\otimes\chi_B.
\]
Then \(\langle\chi_i,\psi_i\rangle=0\) and \(\langle\chi_i,D_i\psi_i\rangle=e\). All fixed polynomial moments and kinetic form norms needed below are bounded uniformly in \(e,d\), by the exponential mass and gradient estimates and the product rule for the linear multiplier. Orthogonality in each factor gives \(\langle\chi,(H_0-e_{AB})\psi\rangle=0\).

For separately neutral counts the constant and linear terms of \(V\) in the internal offsets cancel identically. Taylor expansion through second order gives
\[
 \langle\chi,V\psi\rangle
       =d^{-3} e^{T}(I-3ee^{T})e+O(d^{-4})
       =-2d^{-3}+O(d^{-4}).
\]
Here the mixed quadratic term of the kernel is the negative of its Hessian contracted against the dipoles, and pure terms vanish by neutrality. On the disjoint supports the remainder is bounded by a constant times the cubic offset moments divided by \(d^4\). In addition \(\langle\chi,(H_0+V-e_{AB})\chi\rangle\) is bounded above uniformly, by the kinetic bounds, fixed nuclear repulsion, Coulomb form bounds and separation. Thus the trial \(\psi+\tau d^{-3}\chi\) has expectation of \(H_0+V-e_{AB}\) before normalization bounded above by
\[
       O(\exp(-\beta d))-4\tau d^{-6}+O(\tau d^{-7})+O(\tau^2d^{-6}).
\]
Fix a sufficiently small \(\tau>0\) and then take \(d\) large. Its normalized version \(\Psi_{AB}\) has energy at most \(e_{AB}-\kappa d^{-6}\) for some \(\kappa>0\). It has exactly neutral electron counts in each ball and uniformly bounded internal moments. This placement represents the neutral-contact label of \(AB\).

**Introducing \(C\).** Use \(A\) at the origin, \(B\) at \(de\) and \(C\) at \(S w\), with \(|w|=1\), \(w\cdot e\le0\). Use the preceding state times a neutral \(C\) ground state cut off at radius \(d/8\). For a fixed large constant \(K\), take \(S\ge d^2/K\) and \(d\) sufficiently large relative to \(K\). The cross expectation between \(C\) and the pair is
\[
 S^{-3}(\overline D_A+\overline D_B)^T(I-3ww^T)\overline D_C
                       + O((1+d)S^{-4}),                                \tag{5}
\]
where the bars indicate the expectations in the trial states. To see this, expand each of \(AC,BC\) about its own center displacement. The separate counts are neutral even in the correlated state, so the first nonzero term is the displayed dipole coupling for that displacement, with remainder bounded by the third moments times \(O(S^{-4})\). Replacing the \(BC\) dipole kernel by that at \(S w\) costs \(O(d S^{-4})\) by differentiation. The product with \(C\) factors the dipole expectations.

The leading angular coefficient in (5) is even and has spherical mean zero. Choose a single \(w\) in the specified hemisphere with that coefficient nonpositive. The remainder is \(O_K(d^{-7})\) for the entire motion, and the extra cutoff error is exponentially small in \(d\). Hence the trial stays strictly below the triple threshold while \(S\) decreases from arbitrarily large values to \(d^2/K\).

Now keep \(S=d^2/K\) fixed and send \(B\) out on its ray. The ionic allocation has \(q_B=0\), \(q_A q_C<0\). The \(BC\) distance is at least \(S\) and at least the current \(AB\) distance by the hemisphere choice. Applying (1) with the ionic counts, the energy excess is bounded above by
\[
                     -|q_A q_C| K/d^2 + C_0/d^2
\]
uniformly throughout this last motion, with \(C_0\) independent of \(K\), since every separation is at least \(d\). Choose \(K>C_0/|q_A q_C|\) first and then \(d\) sufficiently large for both trials. This joins the initial neutral contact to the opposite pair \(AC\) without exceeding the threshold. All outside spectators can be kept neutral and at infinity. This completes the triangle argument in every case.

### 6. Conclusion

If the fully neutral allocation is optimal, any two neutral-contact labels for pairs sharing an index agree by §§4–5. Disjoint pairs are linked by a pair with one index in each. For \(k=2\) there is just one pair. If there is also an ionic optimum, any opposite pair has neutral contacts at arbitrarily large separation and its label agrees with both the common ionic and the common neutral label. If the fully neutral allocation is unavailable, §§1–3 already classify every sublevel contact in the ionic class.

Thus every sufficiently distant sublevel contact has the same label. The threshold for classifying the contacts is uniform over rotations of the fixed shapes by (1)–(3) and the stated two-body input. The special paths used to identify different pair labels need only be constructed once per comparison, at any sufficiently large radii. Their intermediate configurations always have fewer than \(k\) groups. The argument makes no assumption of a continuous choice of ground states, electron allocation or contact as the original configurations vary.

## Part VII. Reassembling flexible paths

Let \(X=\{\bar E\le c+1\}\) in the compactification of Part I. It is a compact metrizable space, with continuous energy. Let \(S=\{\bar E\le c\}\) and \(S_j\subset S\) be the configurations with at most \(j\) groups. Write \(\ell\) for the label of a point of \(S_1\) by its path component in \(S_1\), with the discrete topology on the set of labels. It is locally constant by Part I. The goal is to extend this label locally constantly to all of \(S\).

### Density of the finite part

Every \(y\in S\) with \(k\ge2\) groups is approached by points of \(S_1\). If \(\bar E(y)<c\) this follows by cluster convergence. If \(\bar E(y)=c\), first join two groups into a finite pair at arbitrarily large distance gaining a strict energy decrease with the other groups at infinity. For an ionic optimum use an opposite pair and the monopole trial in Part VI. For a neutral optimum choose any pair with their neutral total count. Its limiting energy is the sum of their neutral energies by optimality of the full tuple. At the fixed orientations there are strictly attractive placements at arbitrarily large radii by the spherical averaging and comparison in Part II, including for ties. For either choice keep the pair in the chosen placement and take the other groups to sufficiently distant finite positions. Cluster convergence preserves the strict inequality, since the given allocation is an upper bound on the split energy. Choosing all remaining distances larger than an increasing sequence tending to infinity gives convergence to \(y\), without rotating its prescribed internal vectors.

### Extension by induction

Assume the label locally constant on \(S_{k-1}\). Fix \(y\in S_k\setminus S_{k-1}\), with its \(k\) internally finite groups. We show that all points of \(S_1\) sufficiently close to \(y\) have one common label.

If \(\bar E(y)<c\), choose small convex neighborhoods of the centered internal positions at \(y\) and a large lower bound \(D_0\) on all center separations. The resulting finite configurations can be required to have energy less than \(c\), by continuity at \(y\), and to have no collisions. They are path connected. In fact, interpolate internal shapes in the small neighborhoods. For the centers take any path of distinct points between their two arrangements, which has a strictly positive minimum distance by compactness. Dilate that entire center path by a common large factor, attaching the two radial dilation paths at its endpoints, to stay above \(D_0\). This proves the claim in this case.

Suppose \(\bar E(y)=c\). Fix the moving member of Part II using the largest first binding at \(y\). Choose a **single** finite radius \(R\) larger than its uniform descent threshold near \(y\) and the label threshold of Part VI for the fixed shapes at \(y\). Write \(a_y\) for the common label of the distant contacts from Part VI, which exist by the density argument. Consider any sequence \(z_n\in S_1\) tending to \(y\). With the partition of nuclei specified by \(y\), the internal positions of \(z_n\) converge to those at \(y\), and all center distances diverge. Eventually all fixed centers are mutually more than \(2R\) apart. By Part II, at the **actual shapes of \(z_n\)** there is a finite path in \(S_1\) to a contact at radius \(R\), moving only the selected member. Recenter by translation if necessary. Call the endpoint \(z'_n\), so that \(\ell(z'_n)=\ell(z_n)\).

From any subsequence one can extract a further subsequence with fixed contacted partner and convergent contact displacement on the radius-\(R\) sphere. All other centers stayed fixed, so the limit has precisely those two groups joined and the others mutually separated from them and each other. The internal shapes are now exactly those at \(y\). Continuity gives energy at most \(c\), and the point lies in \(S_{k-1}\). Part VI gives its label \(a_y\). By the induction hypothesis the labels of \(z'_n\) along this further subsequence eventually equal \(a_y\). It follows that the original sequence eventually has this label, since otherwise one could start with the subsequence of exceptions. Metrizability proves the required neighborhood assertion.

Give each new point its common nearby finite label. This is well-defined by density. To see local constancy on \(S_k\), take any point of it and an ambient open neighborhood on which all finite sublevel points have its label. Such a neighborhood exists also for old points by the induction hypothesis. At every other point of \(S_k\) in this neighborhood use a sequence of finite sublevel points within the neighborhood converging to that point. Its assigned label is necessarily the same. This proves the induction. Since \(k\le M\), we now have a locally constant extension on \(S\).

### Attainment

If the two endpoints had distinct labels, the fiber of the first label and its complement in \(S\) would be disjoint closed subsets of \(X\), covering \(S\). Choose disjoint open neighborhoods of them in \(X\). On the compact complement of their union, if nonempty, the energy has minimum strictly above \(c\). Consequently for some \(0<\epsilon<1\), the sublevel at \(c+\epsilon\) lies inside those disjoint neighborhoods. This contradicts the connected image of a finite path between the endpoints of maximum less than \(c+\epsilon\), which exists by definition of the infimum and lies entirely in \(X\).

The labels therefore agree. By the definition of the original labels this gives a path in \(S_1\) itself, consisting entirely of finite collision-free configurations with energy at most \(c\). Its maximum equals \(c\) by the minimax definition. The maximum of the finitely many continuous pair distances on this compact path is a finite bound for the requested sequence. This proves the theorem.

**Endpoint hypotheses and the strict barrier.** [Anapolitanos–Lewin, Conjecture 1.2, (9)–(10), pp. 6–7](https://arxiv.org/pdf/1809.06110v2#page=7) asks, for \(N=\sum_j Z_j\), two local minima of the nuclear energy and \(c>\max(E(R^0),E(R^1))\), for paths with the given endpoints whose maxima tend to \(c\) and whose nuclear positions are bounded uniformly in the path index and time. We explain the two replacements separately.

1. **Endpoint minima.** Part I gives a locally constant path-component label at every finite point of the closed sublevel, including points on its boundary. The induction above extends these labels for a fixed level without using the endpoints. The descent and strict trial inequalities in Parts II–VI concern separated groups only. No step starts a deformation at either prescribed endpoint or requires a neighborhood in its basin. Thus membership of the endpoints in \(S_1\) suffices to test equality of their labels.
2. **Barrier height.** Every competitor contains both endpoints, so \(c\ge\max(E(R^0),E(R^1))\), with equality allowed. This places both endpoints in \(S_1\) even when neither lies in the strict sublevel. The positive gap in the separation argument was deduced **conditionally on distinct labels**, by compactness away from the two open neighborhoods. It is a gap above \(c\) on a separating set. For every \(\epsilon>0\) a competitor of maximum \(<c+\epsilon\) exists by the infimum property, contradicting that conditional gap. This works unchanged if either or both endpoint energies equal \(c\). The auxiliary result called `strict_barrier` formalizes this conditional separation.

The resulting path has compact image also after restoring the prescribed translations by the interpolation in Part I. Repeating it gives the absolute position bound (10) as well as a separation bound. This argument concerns path attainment and implies no additional critical-point conclusion when endpoint heights equal the minimax value. \(\square\)
