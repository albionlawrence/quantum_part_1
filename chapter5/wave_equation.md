# The Schroedinger wave function and its dynamics


## Operators and expectation values

Consistent with the rules ${\hat x}^i \ket{\psi} = \ket{x^i \psi}$, and ${\hat p}_i \ket{\psi} = \ket{\frac{\hbar}{i}\frac{\del}{\del x^i}\psi}$, we simply write
```{math}
\begin{align}
& x^i: \psi \to x^i\psi\\
& p_i: \psi \to \frac{\hbar}{i} \frac{\del}{\del x^i} \psi
\end{align}
```

To find inner products, recall that $\brket{\chi}{\psi} = \int d^d x \chi^*(x) \psi(x)$. Thus
```{math}
:label: op_ev
\begin{align}
& \bra{\chi}{\hat x}^i \ket{\psi} = \brket{\chi}{x^i\psi} = \int d^d x \chi^*(x) x^i \psi(x)\\
& \bra{\chi}{|hat p}^i \ket{\psi} = \int d^d x \chi^*(x) \frac{\hbar}{i} \frac{\del}{\del x^i} \psi(x)
\end{align}
```

It is easy to show from this representation that ${\hat x}, {\hat p}$ are Hermitian. To see this, recall that the adjoint map takes $O\ket{\chi} \to \bra{\chi}O^{\dagger}$. We want to show that $\bra{\chi}O\ket{\psi} = \bra{\chi}O^{\dagger}\ket{\psi}$ for all $\ket{\chi},\ket{\psi}$. For the position operator, $x^i\ket{\chi} = \ket{x^i\chi}$ and $\bra{x^i \chi} = \bra{\chi}(x^i)^{\dagger}$. But
```{math}
\begin{align}
\brket{x^i \chi}{\psi} & = \bra{\chi}(x^i)^{\dagger}\ket{\psi}\\
& = \int d^d x (x^i \chi)^* \psi \\
& = \int d^d x \chi^* x^i \psi \\
& = \int d^d x \chi^*(x^i\psi) = \bra{\chi} x^i \ket{\psi}
\end{align}
```
so that $x^i = (x^i)^{\dagger}$. 

For ${\hat p}_i$ it is slightly more complicated. Now since 
```{math}
{\hat p}_i \ket{\chi} = \ket{\frac{\hbar}{i}\frac{\del}{\del x^i}\chi}
```
this mwans that
```{math}
\begin{align}
\brket{\frac{\hbar}{i}\frac{\del}{\del x^i}\chi}{\psi} & = \bra{\chi}{\hat p}_i^{\dagger}\ket{\psi}\\
& = \int d^d x (\frac{\hbar}{i}\frac{\del\chi}{\del x^i})^*\psi\\
& = - \int d^d x \frac{\hbar}{i} \frac{\del \chi^*}{\del x^i} \psi\\
& = \int d^d x \chi^* \frac{\hbar}{i} \frac{\del}{\del x^i} \psi\\
& = \bra{\chi} {\hat p}_i \ket{\psi}
\end{align}
```
where in the second to last line we integrated by parts. Since the functions must be square integrable, they vanish at infinity, and the boundary term you get from integrating by parts should vanish also.


