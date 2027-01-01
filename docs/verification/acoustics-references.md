# Acoustics: published results and references

The reference values the acoustic boundary element work (RFC 0005) is checked against, each with
where it is published. No value here comes from another program: every one is a closed form, a
number printed in a paper, book or standard, or a measurement reported in a paper.

How to read the status column:

- **computed**: evaluated here from the closed form stated beside it, which is the reference. The
  formula's source is cited; the numbers can be reproduced by anyone.
- **recalled**: a value or formula cited from memory of the publication. It is checked against
  the publication before an oracle case uses it, and this page is corrected if it differs.
- **confirmed**: checked against the publication, with the page, table or equation.
- **wanted**: a published result we know exists and have not yet got the numbers of.

Conventions: SI units, time dependence \(e^{+i\omega t}\), outgoing waves \(e^{-ikr}/r\),
\(k = \omega/c\), \(a\) a radius, \(z_0 = \rho c\). A source that uses \(e^{-i\omega t}\) gives the
complex conjugate.

## 1. Reference quantities and the fluid

| Quantity | Value | Source | Status |
|---|---|---|---|
| Reference sound pressure | 20 µPa (RMS) | ISO 1683:2015; ISO 80000-8:2020 | recalled |
| Reference sound power | 1 pW | ISO 1683:2015 | recalled |
| Standard atmosphere, sea level, 15 °C: density | 1.225 kg/m³ | ISO 2533:1975, table 1 | recalled |
| The same: speed of sound | 340.294 m/s | ISO 2533:1975 | recalled |
| The same: dynamic viscosity | 1.7894 × 10⁻⁵ Pa·s | ISO 2533:1975 | recalled |
| Ratio of specific heats of air | 1.400 | ISO 2533:1975 | recalled |
| Speed of sound in dry air against temperature | \(c = 343.2\sqrt{T/293.15}\) m/s | ISO 9613-1:1993 | recalled |
| Atmospheric absorption of sound | formulas and tables | ISO 9613-1:1993 | wanted (only if a lossy fluid is offered) |

The fluid of every oracle case states its own density and speed of sound; none takes a default.

## 2. Radiation from spheres

### 2.1 Pulsating sphere

Radial velocity \(v\) on a sphere of radius \(a\):

\[
p(r) = z_0 v\,\frac{ika}{1+ika}\,\frac{a}{r}\,e^{-ik(r-a)} .
\]

Source: P. M. Morse and K. U. Ingard, *Theoretical Acoustics*, McGraw-Hill 1968, §7.1; A. D.
Pierce, *Acoustics*, 1989, §4.1; L. E. Kinsler, A. R. Frey, A. B. Coppens and J. V. Sanders,
*Fundamentals of Acoustics*, 4th ed., Wiley 2000, §7.1 (recalled).

Surface pressure over \(z_0 v\) (computed):

| \(ka\) | Real | Imaginary | Magnitude | Phase |
|---|---|---|---|---|
| 0.1 | 0.009901 | 0.099010 | 0.099504 | 84.289° |
| 0.5 | 0.200000 | 0.400000 | 0.447214 | 63.435° |
| 1 | 0.500000 | 0.500000 | 0.707107 | 45.000° |
| 2 | 0.800000 | 0.400000 | 0.894427 | 26.565° |
| 3 | 0.900000 | 0.300000 | 0.948683 | 18.435° |
| 6 | 0.972973 | 0.162162 | 0.986394 | 9.462° |

Radiated power \(W = 2\pi a^2 z_0 |v|^2 (ka)^2/(1+(ka)^2)\) for a peak amplitude \(v\).

### 2.2 Oscillating sphere

A rigid sphere moving along an axis with velocity \(u\), radial velocity \(u\cos\theta\):

\[
p(a,\theta) = z_0 u \cos\theta\;\frac{ika\,(1+ika)}{2(1+ika)-(ka)^2} .
\]

Source: Morse and Ingard 1968, §7.1; Pierce 1989, §4.2 (recalled). At low \(ka\) the force on
the sphere is that of an added mass of half the displaced fluid, \(\tfrac{2}{3}\pi a^3\rho\)
(H. Lamb, *Hydrodynamics*, 6th ed., 1932, §92; recalled).

Surface pressure on the axis over \(z_0 u\) (computed):

| \(ka\) | Real | Imaginary |
|---|---|---|
| 0.5 | 0.015385 | 0.276923 |
| 1 | 0.200000 | 0.600000 |
| 2 | 0.800000 | 0.600000 |
| 3 | 0.952941 | 0.388235 |
| 6 | 0.996923 | 0.175385 |

The far-field pattern is \(\cos\theta\) at every frequency.

## 3. Interior of a sphere and irregular frequencies

Uniform inward velocity \(v\) on the wall of a spherical cavity:

\[
p(r) = i z_0 v\,\frac{j_0(kr)}{j_0'(ka)}, \qquad j_0(x) = \frac{\sin x}{x} .
\]

At low \(ka\) the wall pressure tends to \(-3 i z_0 v/(ka)\), the compliance \(V/\rho c^2\) of the
enclosed volume. Source: Morse and Ingard 1968, §9.4 (recalled); the formula follows from
separation of variables.

Roots of the spherical Bessel functions (computed; tabulated in M. Abramowitz and I. A. Stegun,
*Handbook of Mathematical Functions*, NBS 1964, table 10.6, and in the NIST Digital Library of
Mathematical Functions, §10.21 and §10.58, which are free to read):

| Function | Roots \(ka\) | What happens there |
|---|---|---|
| \(j_0\) | 3.14159, 6.28319, 9.42478 | interior Dirichlet modes of the sphere: the plain exterior equation of a sphere has no unique solution (H. A. Schenck, J. Acoust. Soc. Am. 44(1), 1968, 41–58) |
| \(j_1\) | 4.49341, 7.72525 | the same, for motion with a \(\cos\theta\) pattern |
| \(j_2\) | 5.76346, 9.09501 | the same, next order |
| \(j_3\) | 6.98793 | the same, next order |
| \(j_1'\) | 2.08158, 5.94037 | lowest resonances of a rigid-walled spherical cavity |
| \(j_2'\) | 3.34209, 7.28993 | next resonances of the rigid cavity |
| \(j_0'\) | 4.49341, 7.72525 | radially symmetric resonances of the rigid cavity; the pulsating-wall solution above has its poles here |
| \(j_3'\) | 4.51410 | next resonance of the rigid cavity |

That the combined equation \((\tfrac12 I - K + \alpha T)\) has a unique solution for every real
\(k\) when \(\operatorname{Im}\alpha \neq 0\): A. J. Burton and G. F. Miller, Proc. R. Soc. Lond. A
323, 1971, 201–210 (recalled).

The coupling factor, from W. Kreuzer, "About the Burton-Miller factor in the low frequency
region", Eng. Anal. Bound. Elem. 167, 2024, 105883, free as arXiv:2405.10722 (confirmed: abstract
and §§1–4.1 read; §§4.2–5 not yet):

| Factor | Where it comes from, as Kreuzer reports it |
|---|---|
| \(\lvert\alpha\rvert = 1/k\) | "the most commonly used factor", "quasi optimal, at least in the high frequency limit"; analysed by S. Amini, Applicable Analysis 35, 1990, 75–92 |
| \(\lvert\alpha\rvert = \min(2, 1/k)\) | Amini's choice: constant at low \(k\) (for a sphere of radius 1 m, below about 27 Hz) |
| \(\lvert\alpha\rvert = k/\max(k^2, 50)\) | Duhamel's, for two-dimensional elements; constant-times-\(k\) at low frequency |
| \(\lvert\alpha\rvert = \min(1/3, \lambda/D)\), \(D\) the body's diameter | chosen for the fewest GMRES iterations, scaling the other equation |

With \(1/k\) the error of the combined equation grows towards \(k = 0\); a factor that stays
constant or scales with \(k\) there avoids it (Kreuzer 2024, §2). The sign of the imaginary part
depends on the time convention and on the direction of the normal (§1); it is derived for this
page's conventions when the equation is written, not copied. Kreuzer's test is a sound-hard sphere
in a plane wave, constant triangles, 1,280 and 5,120 elements, \(c\) = 340 m/s, \(\rho\) = 1.3 kg/m³;
its errors are in figures (values wanted).

## 4. Circular piston in a rigid plane

Radiation impedance of a piston of radius \(a\) moving with uniform velocity, over
\(z_0 \pi a^2\):

\[
\frac{Z}{z_0\pi a^2} = R_1(2ka) + i X_1(2ka), \qquad
R_1(x) = 1 - \frac{2J_1(x)}{x}, \qquad X_1(x) = \frac{2\mathbf{H}_1(x)}{x},
\]

with \(J_1\) the Bessel function and \(\mathbf{H}_1\) the Struve function. Source: Lord Rayleigh,
*The Theory of Sound*, vol. 2, 2nd ed., 1896, §302; Kinsler et al. 2000, §7.5; Pierce 1989, §5.4
(recalled). Tabulated in Kinsler et al., appendix (recalled).

Computed:

| \(ka\) | \(R_1\) | \(X_1\) |
|---|---|---|
| 0.25 | 0.030926 | 0.208695 |
| 0.5 | 0.119899 | 0.396915 |
| 1 | 0.423275 | 0.646764 |
| 2 | 1.033022 | 0.534863 |
| 3 | 1.092228 | 0.159392 |
| 5 | 0.991305 | 0.178366 |

Limits (recalled, and they follow from the series): \(R_1 \to (ka)^2/2\) and
\(X_1 \to 8ka/(3\pi)\) as \(ka \to 0\); the second is a mass of air \(\tfrac{8}{3}\rho a^3\), an
end correction of \(8a/(3\pi) = 0.8488\,a\).

Pressure on the axis at distance \(r\) from the piston's centre:

\[
|p(r)| = 2 z_0 |v|\,\left|\sin\!\left(\tfrac{k}{2}\left(\sqrt{r^2+a^2}-r\right)\right)\right| ,
\]

and the far-field pattern \(2J_1(ka\sin\theta)/(ka\sin\theta)\). Source: Kinsler et al. 2000,
§7.4 (recalled).

End corrections of an open pipe at low frequency (recalled):

| Case | End correction | Source |
|---|---|---|
| Flanged, piston approximation | \(0.8488\,a\) | Rayleigh 1896, §307 |
| Flanged, exact | \(0.8217\,a\) | L. V. King, Phil. Mag. 21, 1936, 128–144; Y. Nomura, I. Yamamura and S. Inawashiro, J. Phys. Soc. Jpn. 15, 1960, 510–517 |
| Unflanged | \(0.6133\,a\) | H. Levine and J. Schwinger, Phys. Rev. 73(4), 1948, 383–406 |

## 5. Scattering by a rigid sphere

A plane wave \(p_0 e^{-ikz}\) on a fixed rigid sphere. The total pressure on the surface, with
\(\theta\) from the direction the wave travels in:

\[
\frac{p(a,\theta)}{p_0} = \sum_{n=0}^{\infty} (2n+1)(-i)^n P_n(\cos\theta)
\left[j_n(ka) - \frac{j_n'(ka)}{h_n^{(2)\prime}(ka)}\,h_n^{(2)}(ka)\right] .
\]

Source: Morse and Ingard 1968, §8.2; J. J. Bowman, T. B. A. Senior and P. L. E. Uslenghi,
*Electromagnetic and Acoustic Scattering by Simple Shapes*, North-Holland 1969, ch. 10 (recalled).

Magnitude of the surface pressure over \(p_0\) (computed, 60 terms):

| \(ka\) | 180° (facing the source) | 135° | 90° | 45° | 0° (shadow) |
|---|---|---|---|---|---|
| 0.5 | 1.08497 | 1.03463 | 0.96333 | 0.98339 | 1.01927 |
| 1 | 1.41840 | 1.29173 | 0.97330 | 0.92674 | 1.06812 |
| 3 | 1.77435 | 1.63205 | 1.17836 | 0.66801 | 1.15129 |
| 6 | 1.89998 | 1.78745 | 1.29701 | 0.59737 | 1.12996 |

At high \(ka\) the pressure facing the source tends to 2 (doubling at a rigid wall).

Measured: F. M. Wiener, "Sound diffraction by rigid spheres and circular cylinders", J. Acoust.
Soc. Am. 19(3), 1947, 444–451, reports the measured surface pressure of a rigid sphere against
angle and \(ka\) beside this series (recalled; the measured values are wanted).

## 6. Ducts and rooms

**Rigid duct**, length \(L\), area \(A\), below its first cross mode, with volume flows \(U\) in at
both ends:

\[
\begin{bmatrix} p_1 \\ p_2 \end{bmatrix}
= -i\,\frac{z_0}{A}\begin{bmatrix}\cot kL & \csc kL \\ \csc kL & \cot kL\end{bmatrix}
\begin{bmatrix} U_1 \\ U_2 \end{bmatrix} .
\]

Source: Kinsler et al. 2000, §10.2; Pierce 1989, §7.4 (recalled).

**Rigid rectangular room** \(L_x \times L_y \times L_z\): natural frequencies

\[
f_{lmn} = \frac{c}{2}\sqrt{\left(\frac{l}{L_x}\right)^2+\left(\frac{m}{L_y}\right)^2+\left(\frac{n}{L_z}\right)^2},
\]

and the pressure of a source as a sum over these modes. Source: Morse and Ingard 1968, §9.4;
H. Kuttruff, *Room Acoustics*, 5th ed., Spon 2009, §3.1–3.2 (recalled).

**Tube closed by a surface of impedance \(Z\)**: reflection coefficient \((Z - z_0)/(Z + z_0)\) at
normal incidence; this is also the definition the measurement standard uses, ISO 10534-2:1998
(recalled).

## 7. Absorbing surfaces and porous materials

With \(X = f/\sigma\) (\(f\) in Hz, flow resistivity \(\sigma\) in Pa·s/m²), characteristic
impedance \(Z_c\) and wavenumber \(k_c\) of a fibrous material, for \(e^{+i\omega t}\) (all recalled;
checked against the papers before use):

| Model | \(Z_c / z_0\) | \(k_c / k\) | Stated range | Source |
|---|---|---|---|---|
| Delany and Bazley | \(1 + 0.0571 X^{-0.754} - i\,0.087 X^{-0.732}\) | \(1 + 0.0978 X^{-0.700} - i\,0.189 X^{-0.595}\) | \(0.01 < X < 1\) | M. E. Delany and E. N. Bazley, Applied Acoustics 3(2), 1970, 105–116 |
| Miki | \(1 + 0.070 X^{-0.632} - i\,0.107 X^{-0.632}\) | \(1 + 0.109 X^{-0.618} - i\,0.160 X^{-0.618}\) | as Delany and Bazley, with better behaviour below it | Y. Miki, J. Acoust. Soc. Jpn. (E) 11(1), 1990, 19–24 (free on J-STAGE) |

Both papers state \(X\) with \(\sigma\) in their own units; the conversion is checked when the
model is written.

A point source above a locally reacting plane: the reflected wave is the image source times
\(Q = R_p + (1-R_p)F(w)\), with \(R_p\) the plane-wave reflection coefficient and \(F\) the
boundary loss factor of the numerical distance \(w\). Source: C. F. Chien and W. W. Soroka,
J. Sound Vib. 43(1), 1975, 9–20; K. Attenborough, S. I. Hayek and J. M. Lawther, J. Acoust. Soc.
Am. 68(5), 1980, 1493–1501 (both confirmed to exist; formula recalled).

## 8. Discretisation

| Result | Source | Status |
|---|---|---|
| Six constant or linear elements per wavelength as the usual rule, with the error it gives for constant, linear and quadratic elements in a long duct | S. Marburg, J. Comput. Acoust. 10(1), 2002, 25–51 | confirmed to exist; the reported errors are wanted |
| Discontinuous elements do better than continuous ones, and their nodes belong at the zeros of the Legendre polynomials | S. Marburg and S. Schneider, J. Comput. Acoust. 11(3), 2003, 363–386 | abstract confirmed; node positions and errors wanted |
| Seven-point, degree-five rule on the triangle and the higher rules | D. A. Dunavant, Int. J. Numer. Methods Eng. 21, 1985, 1129–1148; the degree-five rule is also in Abramowitz and Stegun 1964, §25.4.63 | recalled |

## 9. Published benchmark problems

The benchmark platform of the European Acoustics Association's Technical Committee on
Computational Acoustics (M. Hornikx, M. Kaltenbacher and S. Marburg, "A platform for benchmark
cases in computational acoustics", Acta Acust. united Ac. 101(4), 2015, 811–820). The case
descriptions are free to read on the platform's pages at TU Wien; the Radiatterer is also on
Zenodo (doi:10.5281/zenodo.8419879) under CC BY 4.0. What follows is from the case descriptions
(confirmed).

| Case | Statement | Reference |
|---|---|---|
| **Duct** | Air (\(\rho\) = 1.3 kg/m³, \(c\) = 340 m/s) in a duct 3.4 m long, 0.2 m × 0.2 m. Rigid walls; \(v_x\) = 1 m/s at \(x = 0\); impedance \(\rho c\) at \(x = l\). Pressure at \((l, 0, 0)\), 850 to 3400 Hz in steps of 425 Hz. Cross modes at 850, 1700, 2550, 3400 Hz | Theory: a travelling wave fully absorbed at the end, so \(\lvert p\rvert = \rho c\,\lvert v_x\rvert\) = 442 Pa at every frequency (the value computed here from the description's statement that the magnitude is constant). Analysed in S. Marburg, J. Comput. Acoust. 10(1), 2002, 25–51, and Acta Acust. united Ac. 91(6), 2005, 1063–1078 |
| **Cat's eye** | A sphere of radius 1 m with the octant of positive \(x\), \(y\), \(z\) cut out. Same air. \(v_n\) = 1 m/s on the spherical surface, the cut faces rigid. Pressure at points \((\pm R/\sqrt3, \pm R/\sqrt3, \pm R/\sqrt3)\) | At the point behind the cut, the pressure is smooth in frequency and tends to the pulsating sphere's (§2.1), which shows irregular frequencies at once. An analytic series solution by F. P. Mechel is cited in the description (reference wanted). A boundary element solution by S. Marburg is published on the platform (values wanted) |
| **Radiatterer** | A cuboid 2.5 × 2.0 × 1.7 m with 21 smaller cuboids cut out (table in the description), which makes open cavities and a Helmholtz resonator. Same air. \(v_n\) = 1 mm/s on all surfaces. Pressure at six points and radiated power, 0.5 to 1000 Hz in steps of 0.5 Hz | A boundary element solution by S. Marburg is published on the platform and on Zenodo (values wanted). No closed form |
| **PAC-MAN** | Two-dimensional: a circle of radius 1 m with a wedge of \(\pm\pi/6\) cut out; air \(\rho\) = 1.2041 kg/m³, \(c\) = 343.21 m/s; four excitations; 72 points on a circle of radius 2 m; octave bands from 16 Hz to 4 kHz | Analytic: H. Ziegelwanger and P. Reiter, J. Comput. Phys. 346, 2017, 152–171. Needs a two-dimensional solver, which RFC 0005 does not propose |

The published solutions of the cat's eye and the radiatterer are numerical results printed by
their author as the benchmark's reference. They are cited as published benchmark values
(docs/verification.md); no program is run to obtain them. The duct and the sphere limits are
theory and come first.

Also: S. Marburg and S. Amini, "Cat's eye radiation with boundary elements: comparative study on
treatment of irregular frequencies", J. Comput. Acoust. 13(1), 2005, 21–45 (recalled; values
wanted).

## 10. What is still wanted

Before the oracle cases of RFC 0005 are written, the "wanted" rows above are filled from the
publications: Wiener's measured values, the reported errors per element type, the benchmark
platform's reference results, and Kreuzer's low-frequency factors. A row that cannot be filled
from a public copy stays out of the oracle; the closed forms of §§2–6 are enough for the first
phases.
