# Quiz 11 — Lagrange multipliers shortlist

**Suggested four, in order:** A, B, D, F. They move from one multiplier
equation on a circle to modeling with a budget, two simultaneous
constraints, and a challenge that reverses the cone example from class.
This set fits the choose-two format of [Quiz 11 from 2025](../../../261II2025/Q/11/q11-261-II2025.tex).

| Choice | Role | Answer for the box |
| --- | --- | --- |
| **A** | **Easy — product on a circle** | \(4\) |
| **B** | **Word problem — a tray for a lunar greenhouse** | \(16\,\mathrm{m}^3\) |
| C | Word problem — an underwater survey | \((6,3)\) |
| **D** | **Two constraints — highest point on a tilted circle** | \((-4,0,3)\) |
| E | Two constraints — nearest point, setup only | One vector equation and two constraints |
| **F** | **Challenge — smallest cone around a sphere** | \(64\pi/3\) |
| G | Challenge — two maximizing points on today's circle | Two points |
| H | Challenge — the largest product with two constraints | Three permutations of \((2,2,5)\) |

## A. Easy — product on a circle

**Proposed question.** Use Lagrange multipliers to find the maximum
value of \(f(x,y)=xy\) on the circle \(x^2+y^2=8\).

**Instructor check.** The equations \(y=2\lambda x\) and
\(x=2\lambda y\) give \(y=\pm x\) on the circle. The two candidate
values are \(4\) and \(-4\), so the maximum is \(4\). The objective
level sets are hyperbolas, so students can use the same tangency idea
they saw with straight level lines in class.
[Adapted from HW10, Problem 14](../../HW/10/HW10_withSpace.tex#L85).

## B. Word problem — a tray for a lunar greenhouse

**Proposed question.** A lunar greenhouse needs an open-top rectangular
tray. The floor costs 2 credits per square meter. The front and back
walls each cost 1 credit per square meter, and the two end walls each
cost 2 credits per square meter. With a budget of 48 credits, use
Lagrange multipliers to find the largest volume the tray can hold.

**Instructor check.** For front width \(x\), depth \(y\), and height \(h\),
maximize \(V=xyh\) subject to \(2xy+2xh+4yh=48\). A largest tray uses the
full budget. Multiplying the three multiplier equations by \(x,y,h\),
respectively, makes their left-hand sides all equal to \(V\). Comparing
the right-hand sides gives \(2xy=2xh=4yh=16\). This yields
\((x,y,h)=(4,2,2)\) and \(V=16\,\mathrm{m}^3\). The three cost terms have
product \(16V^2\), which is largest when they are equal by AM–GM.
The cost model combines the container and budget ideas from
[Quiz 11 from 2025, Problems 1 and 4](../../../261II2025/Q/11/q11-261-II2025.tex)
and the [Moodle box-volume problem](../../SourcesUCR/Moodle/preguntas-II.S.2021.RRF.MA-1003.009-top-20260406-2207.html).

## C. Word problem — an underwater survey

**Proposed question.** A robotic submersible will scan a rectangular
patch of seabed with area \(18\,\mathrm{m}^2\). For east–west length
\(x>0\) and north–south length \(y>0\), the scan uses \(x^2+4y^2\)
units of energy because of the current. Use Lagrange multipliers to
find the pair \((x,y)\) that uses the least energy.

**Instructor check.** With \(xy=18\), the equations
\(2x=\lambda y\) and \(8y=\lambda x\) give \(x=2y\), so
\((x,y)=(6,3)\) meters. The reduced energy \(x^2+1296/x^2\) tends to
infinity at both ends of \(x>0\), so the single candidate is the global
minimum. This is a shorter modeling option than B.
[Adapted from HW10, Problem 11](../../HW/10/HW10_withSpace.tex#L73).

## D. Two constraints — highest point on a tilted circle

**Proposed question.** Use Lagrange multipliers to find the point with
the largest \(z\)-coordinate on the intersection of
\[
x^2+y^2+z^2=25,\qquad 3x+4z=0.
\]
For two constraints \(g_1=0\) and \(g_2=0\), use
\(\nabla f=\lambda\nabla g_1+\mu\nabla g_2\).

**Instructor check.** For \(f=z\), the equation reads
\((0,0,1)=\lambda(2x,2y,2z)+\mu(3,0,4)\). Since \(\lambda=0\) would
make \((0,0,1)\) a multiple of \((3,0,4)\), we get \(y=0\). The
constraints then give \((-4,0,3)\) and \((4,0,-3)\), with the former
highest. The constraint gradients are nonzero and perpendicular
along the circle, so the equation captures both extrema.
This reuses the tilted plane from
[Quiz 10, Problem 3](../10/q10-261-II2026.tex)
and the two-multiplier format from
[Quiz 11 from 2025, Problem 3](../../../261II2025/Q/11/q11-261-II2025.tex).

## E. Two constraints — nearest point, setup only

**Proposed question.** Write the Lagrange multiplier system for the
point or points closest to \((1,0,2)\) on the intersection of
\[
x^2+z^2=9,\qquad x+y+z=4.
\]
Use squared distance and leave the system unsolved.

**Instructor check.** The expected system is
\[
\begin{cases}
(2(x-1),\,2y,\,2(z-2))
    =\lambda(2x,0,2z)+\mu(1,1,1),\\
x^2+z^2=9,\\
x+y+z=4.
\end{cases}
\]
Equivalent component equations also work. The plane gradient has a
nonzero \(y\)-component, and the cylinder gradient is nonzero with
zero \(y\)-component. This format follows
[Quiz 11 from 2025, Problem 3](../../../261II2025/Q/11/q11-261-II2025.tex).

## F. Challenge — smallest cone around a sphere

**Proposed question.** A sphere of radius \(2\) is inscribed in a
right circular cone. Its center lies on the cone's axis, and it is
tangent to the base and the curved side. Use Lagrange multipliers to
find the least possible volume of the cone.

**Instructor check.** In a section through the axis, use horizontal
coordinate \(s\) and height \(z\) above the base. If the cone has base
radius \(r\) and height \(h\), one side of the triangle lies on
\(hs+rz=rh\), and the sphere's center is \((0,2)\). Tangency means
the center is distance \(2\) from that line:
\[
\frac{r(h-2)}{\sqrt{h^2+r^2}}=2
\quad\Longrightarrow\quad r^2(h-4)=4h.
\]
Write \(u=r^2\) and minimize \(uh\). The multiplier equations are
\[
h=\lambda(h-4),\qquad u=\lambda(u-4),\qquad u(h-4)=4h.
\]
The first two equations give \(u=h\), so \(h=8\) and \(r=2\sqrt2\).
The volume \(\frac{4\pi}{3}\frac{h^2}{h-4}\) tends to infinity as
\(h\to4^+\) and as \(h\to\infty\), so the single candidate gives the
global minimum \(64\pi/3\).

The challenge is finding the constraint from tangency. To make the
geometry more accessible, add “Take a cross-section through the cone's
axis” or provide an unlabeled sketch of the inscribed circle. This is
the reverse of the inscribed-cone problem from class.

## G. Challenge — two maximizing points on today's circle

**Proposed question.** Use Lagrange multipliers to find every point
where
\[
f(x,y)=(x-2y)\bigl(7+(2x+y)^2\bigr)
\]
attains its absolute maximum on \(x^2+y^2=4\).

**Instructor check.** Set \(u=x-2y\) and \(v=2x+y\). Then
\(u^2+v^2=20\), and the multiplier equations for \(u(7+v^2)\) become
\((7+v^2,2uv)=\lambda(2u,2v)\). The \(v=0\) branch gives values
\(\pm14\sqrt5\). If \(v\ne0\), then \(\lambda=u\), so \(u=\pm3\)
and \(v^2=11\). The maximum \(54\) occurs at \(u=3,\ v=\pm\sqrt{11}\).
The two points are
\[
\left(\frac{3+2v}{5},\frac{-6+v}{5}\right),
\qquad v=\pm\sqrt{11}.
\]
Students can also eliminate \(v^2\) and compare the critical and
endpoint values of \(27u-u^3\). The two linear expressions encode the
gradient direction and its perpendicular from today's example.

## H. Challenge — the largest product with two constraints

**Proposed question.** Use Lagrange multipliers to find all triples
\((x,y,z)\) that maximize \(xyz\) subject to
\[
x+y+z=9,\qquad x^2+y^2+z^2=33.
\]

**Instructor check.** Subtracting pairs of multiplier equations gives
\((x-y)(z+2\mu)=0\) and its cyclic versions, where \(\mu\) multiplies
the sphere constraint. If all coordinates were distinct, the equations
would force \(x=y=z=-2\mu\). Thus two coordinates coincide. Set
\(x=y=t\) and \(z=9-2t\). The sphere equation yields \(t=2\) or
\(t=4\), with products \(20\) and \(16\), respectively. The intersection
is compact, and the constraint gradients are independent because
\((3,3,3)\) lies off the sphere. The maximizers are precisely the three
permutations of \((2,2,5)\).

This is a three-variable follow-up to last year's Cobb–Douglas question.
The equations reward subtracting and factoring before attempting to
eliminate both multipliers.
[Adapted from the UCR extrema list, Exercise 3.8](../../SourcesUCR/Lista-1-MA-1003-Extremos-II-2021.pdf#page=3).
