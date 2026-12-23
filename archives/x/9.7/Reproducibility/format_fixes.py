#!/usr/bin/env python3
from pathlib import Path
R=Path(__file__).resolve().parent
def fix(file,old,new):
 p=R/file;s=p.read_text()
 assert s.count(old)==1,(file,s.count(old),old[:55]);p.write_text(s.replace(old,new,1))
fix('R38_section.tex',r'\text{specified A/B local algebra and bounded distortion}',r'\text{A/B algebra and bounded distortion}')
fix('R40_section.tex','''The R39 quadratures give $m_1=0.8488229384940957$ and
$m_2=0.7274205213476514$, hence $v_W=0.006920140433900\\ldots$.''','''The R39 quadratures give
\\(m_1=0.8488229384940957\\),
\\(m_2=0.7274205213476514\\), and thus
\\(v_W=0.006920140433900\\ldots\\).''')
fix('R42_section.tex',r'''\begin{equation}\label{eq:R42K}
 \frac{2m_ea^2}{\hbar^2}\langle\psi_m,-\tfrac{\hbar^2}{2m_e}
  \Delta_{\Omega_{R,a}}\psi_n\rangle
 =\frac1{N_g}\int\frac{\dd\theta}{2\pi}\,r\dd r\dd\varphi\,
 e^{i(n-m)\theta}\left[A_r^2+
 \frac{A_\varphi^2}{r^2}+\frac{\overline{B_m}B_n}{\rho^2}\right],
\quad N_g=\pi\int_0^1rJ_1(j_{1,1}r)^2\dd r.
\end{equation}''',r'''\begin{equation}\label{eq:R42K}
\begin{aligned}
 \frac{2m_ea^2}{\hbar^2}
 \left\langle\psi_m,-\frac{\hbar^2}{2m_e}
  \Delta_{\Omega_{R,a}}\psi_n\right\rangle
 &=\frac1{N_g}\int\frac{\dd\theta}{2\pi}\,r\dd r\dd\varphi\,
 e^{i(n-m)\theta}\\
 &\qquad\times\left[A_r^2+
 \frac{A_\varphi^2}{r^2}+\frac{\overline{B_m}B_n}{\rho^2}\right],\\
 N_g&=\pi\int_0^1rJ_1(j_{1,1}r)^2\dd r.
\end{aligned}
\end{equation}''')
fix('R42_section.tex',r'''A finite sensing box has an exact \emph{electrostatic weighting mode}
$w(x,y,z)=\sinh[\kappa(L-x)]C(y,z)/\sinh(2\kappa L)$.
This is unity only at the center of its driven face''',r'''A finite sensing box has an exact \emph{electrostatic weighting mode}
\[
 w(x,y,z)=\frac{\sinh[\kappa(L-x)]}{\sinh(2\kappa L)}\,C(y,z).
\]
This is unity only at the center of its driven face''')
fix('R45_section.tex',r'\begin{theorem}[Exact half-turn covariance of the full retarded Maxwell problem]',r'\begin{theorem}[Retarded Maxwell half-turn covariance]')
print('Local source formatting adjusted, with all expressions algebraically unchanged.')
