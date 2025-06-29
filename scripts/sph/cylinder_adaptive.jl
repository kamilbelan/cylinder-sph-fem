module cylinder

using SmoothedParticles
using Printf
using Dates
using CSV
using DataFrames

#geometry

const dom_length = 2.2 	#length of the domain
const dom_width = 0.41 	#width of the domain
const cyl_x = 0.2 	#x coordinate of the cylinder's center
const cyl_y = 0.005 	#y coordinate of the cylinder's center
const cyl_r = 5e-2 	#radius of the cylinder

#fluid parameters

const U = 0.3 		#(maximum) inflow velocity
const U_mean = 2*U/3 	#mean velocity
const L_char = 0.1 	#characteristic length
const rho0 = 1.0 	#referential density of the fluid
const c = 20.0*U 	#numerical speed of sound; a heuristic choice
const μ = 1.0e-3 	#kinematic viscosity

#temporal parameters
const t_end = 10 	#end of the simulation
const t_acc = 1.0 	#time to accelerate to full speed
const t_measure = t_end/2 	#when to start computing drag and lift

#particle markers
const FLUID = 0.
const INFLOW = 1.
const WALL = 2.
const OBSTACLE = 3.

#our (Abstract) Particle structure
mutable struct Particle <: AbstractParticle
	x::RealVector	#position
	u::RealVector	#velocity
	Du::RealVector	#acceleration
	ρ::Float64	#density
	Dρ::Float64	#density rate
	m::Float64	#mass
	P::Float64	#pressure
	h::Float64 	#smoothing length
	Dh::Float64 	#smoothing length rate
	type::Float64	#particle type

	Particle(x::RealVector,dr::Float64,h0::Float64, type::Float64=FLUID) = begin
		return new(x,VEC0,VEC0,rho0,0.0,rho0*dr^2,0.0,h0,0.0,type)
	end

end

#create the system
function make_system(h0,bc_width,dr)
	domain = Rectangle(-bc_width, -dom_width/2 - bc_width, dom_length, dom_width/2+bc_width)
	sys = ParticleSystem(Particle, domain, h0)
	import_particles!(sys, "cylinder.vtp",x->Particle(x,dr,h0)) 
	return sys
end

function add_new_particles!(sys::ParticleSystem,bc_width,dr,h0)
	new_particles = Particle[]
	for p in sys.particles
		if p.type == INFLOW && p.x[1]>= 0 
			p.type = FLUID
			x = p.x - bc_width*VECX
			newp = Particle(x,dr,h0,INFLOW)
			push!(new_particles, newp)
		end
	end
	append!(sys.particles, new_particles)
end

#set proper inflow profile

function set_inflow_speed!(p::Particle, t::Float64)
	if p.type == INFLOW
		s = min(1.0, t/t_acc)
		u1 = s*U*(1.0 - (2.0*p.x[2]/dom_width)^2)
		p.u = u1*VECX
	end
end

@inbounds function balance_of_mass!(p::Particle, q::Particle, r::Float64,h0,ν)
	ker = (q.m/q.ρ)*rDwendland2(0.5*(p.h+q.h),r)
	p.Dρ +=p.ρ*ker*(dot(p.x-q.x,p.u-q.u))
	if p.type == FLUID && q.type == FLUID
		p.Dρ += 2*ν/p.ρ*(p.ρ-q.ρ)
	end
end

@inbounds function balance_of_smoothing!(p::Particle,h0)
	p.Dh += -0.5*(p.h/p.ρ)*p.Dρ
end

function set_pressure!(p::Particle,bc_width,h0,dt)
	if p.x[1]>= - bc_width + h0
		p.ρ += p.Dρ*dt
		p.h+=p.Dh*dt
	end
	p.Dρ=0.0
	p.Dh=0.0
	p.P=c^2*(p.ρ-rho0)
end

@inbounds function balance_of_momentum!(p::Particle, q::Particle, r::Float64,h0)
	ker = (q.m/q.ρ)*rDwendland2(0.5*(p.h+q.h),r)
	x_pq = p.x - q.x
	p.Du += -p.ρ*ker*(p.P/p.ρ^2 + q.P/q.ρ^2)*x_pq
	p.Du += p.ρ*8.0*ker*μ/(p.ρ*q.ρ)*dot(p.u-q.u,x_pq)/(r*r + 0.0025*(p.h+q.h)^2)*x_pq
end

# (rescaled since nondimenzionalitaon) gravitational force
function gravity(p::Particle)
	f = RealVector(cyl_x - p.x[1], -p.x[2], 0.0) #CHECK BOUNDARIES
	absf2 = (cyl_x - p.x[1])^2 + p.x[2]^2
	return 0.3*U^2*f/absf2
end

function calculate_force(obstacle::Vector{Particle})::RealVector
	F = sum(p -> p.m*p.Du, obstacle)
	C = 2.0*F/(L_char*U_mean^2)
	return C
end


function accelerate!(p::Particle,dt)
	if p.type == FLUID
		p.u += 0.5*(p.Du + gravity(p))*dt
	end
end

function move!(p::Particle,dt)
	p.Du = VEC0
	if p.type == FLUID || p.type == INFLOW
		p.x += p.u*dt
	end
end

function main(r)
	#setting all qualites dependent of the particle size
	dr = r*(2.0*cyl_r)
	h0=2.4*dr 		#a heuristic choice
	bc_width = 6*dr 	#a heuristic choice
	ν = 0.1*h0*c 	#parameter for pressure stabilization
	dt = 0.1*h0/c 	#time step

	#running the simulation with the given dr

	sys = make_system(h0,bc_width,dr)
	C_SPH = VEC0
	C_ref = RealVector(5.57953523384, 0.010618948146, 0.0)
	nsteps = Int64(round(t_end/dt))
	nsamples = 0
	obstacle = filter(p->p.type == OBSTACLE, sys. particles)

	#start the clock

	t_start = time()

	#Stormer-Verlet scheme
	for k = 1:nsteps
		t = k*dt
		apply!(sys, p->accelerate!(p,dt))
		apply!(sys,p->move!(p,dt))
		add_new_particles!(sys,bc_width,dr,h0)
		apply!(sys,p->set_inflow_speed!(p,t))
		create_cell_list!(sys)
		apply!(sys,(p,q,r)->balance_of_mass!(p,q,r,h0,ν))
		apply!(sys,p->balance_of_smoothing!(p,h0))
		apply!(sys,p->set_pressure!(p,bc_width,h0,dt))
		create_cell_list!(sys)
		apply!(sys,(p,q,r)->balance_of_momentum!(p,q,r,h0))
		apply!(sys,p->accelerate!(p,dt))

		if t > t_measure
			nsamples += 1
			C_SPH += calculate_force(obstacle)
		end


	end
	cpu_time = time() - t_start

	C_SPH = C_SPH/nsamples
	err_drag=abs(C_SPH[1]-C_ref[1])/C_ref[1]
	err_lift=abs(C_SPH[2]-C_ref[2])/C_ref[2]
	@show C_SPH
	@show C_ref

	DOF = count(p->p.type==FLUID, sys.particles)
	println("relative errors = ",[err_drag,err_lift])
	return (
		r          = r,
		DOF        = DOF,
		cpu_time   = cpu_time,
		drag        = C_SPH[1],
		lift        = C_SPH[2],
		err_drag = err_drag,
		err_lift = err_lift,
	)
end
function benchmark()
	pars=[0.079]
	#pars=[0.079, 0.063, 0.052, 0.045, 0.039, 0.031, 0.026]
	results=Vector{NamedTuple}()
	for par in pars
		push!(results, main(par))
	end
	df=DataFrame(results)
	CSV.write("sph_adaptive_results.csv",df)
	return df

end
end


