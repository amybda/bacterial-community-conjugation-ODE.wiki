Once the parameters of the model to set things up as described, and the interaction matrix and growth rates have been calculated, the system of ODEs can be solved. The `scipy` function `solve_ivp()` is used from `t_start < t < t_end` to solve the system of equations:

$$ 
\begin{bmatrix} dDdt \\\ dRdt \\\ dTdt \\\ dC_1dt \\\ ... \end{bmatrix} = 
\begin{bmatrix} dX_Ddt \\\ dX_Rdt \\\ dX_Tdt \\\ dX_{C_1}dt \\\ ... \end{bmatrix} - 
\begin{bmatrix} \mathbf{X}_Dm_D \\\ \mathbf{X}_Rm_R \\\ \mathbf{X}_Tm_T \\\ \mathbf{X}_{C_1}m_{C_1} \\\ ... \end{bmatrix} -
\begin{bmatrix} \mathbf{X}_D\epsilon_Dp(t) \\\ \mathbf{X}_R\epsilon_Rp(t) \\\ \mathbf{X}_T\epsilon_Tp(t) \\\ \mathbf{X}_{C_1}\epsilon_{C_1}p(t) \\\ ... \end{bmatrix} + 
\begin{bmatrix} 0 \\\ - \gamma \\\ \gamma \\\ 0 \\\ ... \end{bmatrix}
$$

where $$dXdt = \mathbf{X} \left[ r + (\mathbf{\alpha} \times \mathbf{X}) \right]$$ and $$\mathbf{m} = 0.001 + 0.01\mathbf{X}$$

`solve_ivp` outputs the array of every timestep a calculation was done, as well as `(t_end + 1) x n_species` array with the population density for each species at each timepoint. This can be used for further analysis and graphing to view the outputs. 