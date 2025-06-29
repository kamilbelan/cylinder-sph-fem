using Plots
using LaTeXStrings
using DataFrames
using CSV
using Colors
using ColorSchemes
gr()

df_sph_classical = CSV.read("sph_classical_results.csv", DataFrame)
df_sph_adaptive  = CSV.read("sph_adaptive_results.csv", DataFrame)
df_fem           = CSV.read("firedrake_results.csv", DataFrame)

ref_drag=5.57953523384
ref_lift=0.010618948146
ref_norm  = sqrt(ref_drag^2 + ref_lift^2)
 
function total_error(d::AbstractVector, l::AbstractVector, refnorm)
    norm  = sqrt.(d.^2 .+ l.^2)              
    return abs.(norm .- refnorm) ./ refnorm    
end

toterr_sph_classical = total_error(df_sph_classical.drag,
                                   df_sph_classical.lift,
                                   ref_norm)

toterr_sph_adaptive  = total_error(df_sph_adaptive.drag,
                                   df_sph_adaptive.lift,
                                   ref_norm)

toterr_fem           = total_error(df_fem.drag,
                                   df_fem.lift,
                                   ref_norm)

df_sph_classical[!,:err_tot] = toterr_sph_classical
df_sph_adaptive[!,:err_tot]  = toterr_sph_adaptive
df_fem[!,:err_tot]           = toterr_fem

# drag vs r 
x = df_fem.r
y1 = df_sph_classical.err_drag
y2 = df_sph_adaptive.err_drag
y3 = df_fem.err_drag

p_rD = plot(x, y1;
	    label      = "classical SPH",
	    marker     = :circle,
	    linestyle  = :solid,
	    xlabel     = L"r", ylabel = L"$\varepsilon_D$",
	    xscale     = :log10, yscale = :log10,
	    minorgrid  = true,
	    legend=:right,
	    title      = L"Relative error of the drag coefficient $C_D$"
	    )
plot!(p_rD, x, y2; label="adaptive SPH", marker=:diamond, linestyle=:dash)
plot!(p_rD, x, y3; label="FEM",           marker=:square, linestyle=:dot)
savefig(p_rD, "p_rD.pdf")

# lift vs r 
x = df_fem.r
y1 = df_sph_classical.err_lift
y2 = df_sph_adaptive.err_lift
y3 = df_fem.err_lift

p_rL = plot(x, y1;
	    label      = "classical SPH",
	    marker     = :circle,
	    linestyle  = :solid,
	    xlabel     = L"r", ylabel = L"$\varepsilon_L$",
	    xscale     = :log10, yscale = :log10,
	    minorgrid  = true,
	    legend=:right,
	    title      = L"Relative error of the lift coefficient $C_L$"
	    )
plot!(p_rL, x, y2; label="adaptive SPH", marker=:diamond, linestyle=:dash)
plot!(p_rL, x, y3; label="FEM",           marker=:square, linestyle=:dot)
savefig(p_rL, "p_rL.pdf")

# toterr vs r
x = df_fem.r
y1 = df_sph_classical.err_tot
y2 = df_sph_adaptive.err_tot
y3 = df_fem.err_tot

p_rT = plot(x, y1;
	    label      = "classical SPH",
	    marker     = :circle,
	    linestyle  = :solid,
	    xlabel     = L"r", ylabel = L"$\varepsilon$",
	    xscale     = :log10, yscale = :log10,
	    minorgrid  = true,
	    legend=:right,
	    title      = "Total relative error"
	    )
plot!(p_rT, x, y2; label="adaptive SPH", marker=:diamond, linestyle=:dash)
plot!(p_rT, x, y3; label="FEM",           marker=:square, linestyle=:dot)
savefig(p_rT, "p_rT.pdf")


#  drag vs DOF 
x1 = df_sph_classical.DOF
x2 = df_sph_adaptive.DOF
x3 = df_fem.DOF
y1 = df_sph_classical.err_drag
y2 = df_sph_adaptive.err_drag
y3 = df_fem.err_drag

p_dofD = plot(x1, y1;
	      label      = "classical SPH",
	      marker     = :circle,
	      linestyle  = :solid,
	      xlabel     = "degrees of freedom", ylabel = L"$\varepsilon_D$",
	      xscale     = :log10, yscale = :log10,
	      minorgrid  = true,
	      title      = L"Relative error of the drag coefficient $C_D$"
	      )
plot!(p_dofD, x2, y2; label="adaptive SPH", marker=:diamond, linestyle=:dash)
plot!(p_dofD, x3, y3; label="FEM",           marker=:square, linestyle=:dot)
savefig(p_dofD, "p_dofD.pdf")

#  lift vs DOF
x1 = df_sph_classical.DOF
x2 = df_sph_adaptive.DOF
x3 = df_fem.DOF
y1 = df_sph_classical.err_lift
y2 = df_sph_adaptive.err_lift
y3 = df_fem.err_lift

p_dofL = plot(x1, y1;
	      label      = "classical SPH",
	      marker     = :circle,
	      linestyle  = :solid,
	      xlabel     = "degrees of freedom", ylabel = L"$\varepsilon_L$",
	      xscale     = :log10, yscale = :log10,
	      minorgrid  = true,
	      title      = L"Relative error of the lift coefficient $C_L$"
	      )
plot!(p_dofL, x2, y2; label="adaptive SPH", marker=:diamond, linestyle=:dash)
plot!(p_dofL, x3, y3; label="FEM",           marker=:square, linestyle=:dot)
savefig(p_dofL, "p_dofL.pdf")

#  toterr vs DOF
x1 = df_sph_classical.DOF
x2 = df_sph_adaptive.DOF
x3 = df_fem.DOF
y1 = df_sph_classical.err_tot
y2 = df_sph_adaptive.err_tot
y3 = df_fem.err_tot

p_dofT = plot(x1, y1;
	      label      = "classical SPH",
	      marker     = :circle,
	      linestyle  = :solid,
	      xlabel     = "degrees of freedom", ylabel = L"$\varepsilon$",
	      xscale     = :log10, yscale = :log10,
	      minorgrid  = true,
	      title      = "Total relative error"
	      )
plot!(p_dofT, x2, y2; label="adaptive SPH", marker=:diamond, linestyle=:dash)
plot!(p_dofT, x3, y3; label="FEM",           marker=:square, linestyle=:dot)
savefig(p_dofT, "p_dofT.pdf")


#  CPU vs r
x = df_fem.r
y1 = 16 .* df_sph_classical.cpu_time
y2 = 16 .* df_sph_adaptive.cpu_time
y3 = 32 .* df_fem.cpu_time

p_rCPU = plot(x, y1;
	      label      = "classical SPH",
	      marker     = :circle,
	      linestyle  = :solid,
	      xlabel     = L"r", ylabel = "CPU time (core-s)",
	      xscale     = :log10, yscale = :log10,
	      minorgrid  = true,
	      legend=:right,
	      title      = "Computational time"
	      )
plot!(p_rCPU, x, y2; label="adaptive SPH", marker=:diamond, linestyle=:dash)
plot!(p_rCPU, x, y3; label="FEM",           marker=:square, linestyle=:dot)
savefig(p_rCPU, "p_rCPU.pdf")

#  CPU vs DOF
x1 = df_sph_classical.DOF
x2 = df_sph_adaptive.DOF
x3 = df_fem.DOF
y1 = 16 .* df_sph_classical.cpu_time
y2 = 16 .* df_sph_adaptive.cpu_time
y3 = 32 .* df_fem.cpu_time


p_dofCPU = plot(x1, y1;
		label      = "classical SPH",
		marker     = :circle,
		linestyle  = :solid,
		xlabel     = "degrees of freedom", ylabel = "CPU time (core-s)",
		xscale     = :log10, yscale = :log10,
		minorgrid  = true,
		title      = "Computational time"
		)
plot!(p_dofCPU, x2, y2; label="adaptive SPH", marker=:diamond, linestyle=:dash)
plot!(p_dofCPU, x3, y3; label="FEM",           marker=:square, linestyle=:dot)
savefig(p_dofCPU, "p_dofCPU.pdf")


# drag vs CPU 
x1 = 16 .* df_sph_classical.cpu_time
x2 = 16 .* df_sph_adaptive.cpu_time
x3 = 32 .* df_fem.cpu_time
y1 = df_sph_classical.err_drag
y2 = df_sph_adaptive.err_drag
y3 = df_fem.err_drag


p_CPUD = plot(x1, y1;
	      label      = "classical SPH",
	      marker     = :circle,
	      linestyle  = :solid,
	      xlabel     = "CPU time (core-s)", ylabel = L"$\varepsilon_D$",
	      xscale     = :log10,
	      yscale = :log10,
	      minorgrid  = true,
	      legend=:bottomright,
	      title      = L"Relative error of the drag coefficient $C_D$"
	      )
plot!(p_CPUD, x2, y2; label="adaptive SPH", marker=:diamond, linestyle=:dash)
plot!(p_CPUD, x3, y3;           label="FEM",           marker=:square, linestyle=:dot)
savefig(p_CPUD, "p_CPUD.pdf")

# lift vs CPU 
x1 = 16 .* df_sph_classical.cpu_time
x2 = 16 .* df_sph_adaptive.cpu_time
x3 = 32 .* df_fem.cpu_time
y1 = df_sph_classical.err_lift
y2 = df_sph_adaptive.err_lift
y3 = df_fem.err_lift


p_CPUL = plot(x1, y1;
	      label      = "classical SPH",
	      marker     = :circle,
	      linestyle  = :solid,
	      xlabel     = "CPU time (core-s)", ylabel = L"$\varepsilon_L$",
	      xscale     = :log10,
	      yscale = :log10,
	      minorgrid  = true,
	      legend=:bottomright,
	      title      = L"Relative error of the lift coefficient $C_L$"
	      )
plot!(p_CPUL, x2, y2; label="adaptive SPH", marker=:diamond, linestyle=:dash)
plot!(p_CPUL, x3, y3;           label="FEM",           marker=:square, linestyle=:dot)
savefig(p_CPUL, "p_CPUL.pdf")

# toterr vs CPU
x1 = 16 .* df_sph_classical.cpu_time
x2 = 16 .* df_sph_adaptive.cpu_time
x3 = 32 .* df_fem.cpu_time
y1 = df_sph_classical.err_tot
y2 = df_sph_adaptive.err_tot
y3 = df_fem.err_tot

p_CPUT = plot(x1, y1;
	      label      = "classical SPH",
	      marker     = :circle,
	      linestyle  = :solid,
	      xlabel     = "CPU time (core-s)", ylabel = L"$\varepsilon$",
	      xscale     = :log10,
	      yscale = :log10,
	      minorgrid  = true,
	      legend=:bottomright,
	      title      = "Total relative error "
	      )
plot!(p_CPUT, x2, y2; label="adaptive SPH", marker=:diamond, linestyle=:dash)
plot!(p_CPUT, x3, y3;           label="FEM",           marker=:square, linestyle=:dot)
savefig(p_CPUT, "p_CPUT.pdf")



#  drag vs r, lift vs r, toterr vs r
plot(p_rD, p_rL, p_rT;layout = (3,1), legend =:left,title="")
savefig("grid_r_error.pdf")

# drag vs CPU, lift vs CPU, toterr vs CPU
plot(p_CPUD, p_CPUL, p_CPUT; layout = (3,1), legend =:topleft,title="")
savefig("grid_cpu_error.pdf")

#drag vs DOF, lift vs DOF, toterr vs DOF
plot(p_dofD,p_dofL, p_dofT;layout=(3,1), title="")
savefig("grid_dof_error.pdf")

# CPU vs r, CPU vs DOF
plot(p_rCPU, p_dofCPU; layout = (2,1),legend =:bottomleft,title="")
savefig("grid_rdof_cpu.pdf")
