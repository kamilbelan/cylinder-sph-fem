module cylinder

using SmoothedParticles
using Printf

#geometry

const dom_length = 2.2 	#length of the domain
const dom_width = 0.41 	#width of the domain
const cyl_x = 0.2 	#x coordinate of the cylinder's center
const cyl_y = 0.005 	#y coordinate of the cylinder's center
const cyl_r = 5e-2 	#radius of the cylinder

#particle size

const N = 120		#"fineness" parameter of the simulation
const dr = 2.0*pi*cyl_r/N 	#number of particles that form the circumference of the cylinder
const h0=2.4*dr 		#a heuristic choice
const bc_width = 6*dr 	#a heuristic choice

#fluid parameters

const U = 0.3 		#(maximum) inflow velocity
const U_mean = 2*U/3 	#mean velocity
const L_char = 0.1 	#characteristic length
const rho0 = 1.0 	#referential density of the fluid
const c = 20.0*U 	#numerical speed of sound; a heuristic choice
const ν = 1.0e-3 	#kinematic viscosity
const μ = 0.1*h0*c 	#parameter for pressure stabilization

#temporal parameters
const dt = 0.1*h0/c 	#time step
const t_end = 20 	#end of the simulation
const dt_frame = max(dt, t_end/200) 	#how often is data saved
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

	Particle(x::RealVector, type=FLUID) = begin
		return new(x,VEC0,VEC0,rho0,0.0,rho0*dr^2,0.0,h0,0.0,type)
	end

end

#create the system
function make_system()
	domain = Rectangle(-bc_width, -dom_width/2 - bc_width, dom_length, dom_width/2+bc_width)
	sys = ParticleSystem(Particle, domain, h0)
	import_particles!(sys, "/usr/users/belank/nmmo403/sph-x-fenics_nmmo403/scripts/sph/cylinder.vtp", x -> Particle(x))
	return sys
end

function add_new_particles!(sys::ParticleSystem)
	new_particles = Particle[]
	for p in sys.particles
		if p.type == INFLOW && p.x[1]>= 0 #CHECK BORDERS
			p.type = FLUID
			x = p.x - bc_width*VECX
			newp = Particle(x,INFLOW)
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

@inbounds function balance_of_mass!(p::Particle, q::Particle, r::Float64)
	ker = (q.m/q.ρ)*rDwendland2(p.h,r)
	p.Dρ += p.ρ*ker*(dot(p.x-q.x,p.u-q.u))
	if p.type == FLUID && q.type == FLUID
		p.Dρ += 2*ν/p.ρ*(p.ρ-q.ρ)
	end
end

@inbounds function balance_of_smoothing!(p::Particle)
	p.Dh += -0.5*(p.h/p.ρ)*p.Dρ
end

function set_pressure!(p::Particle)
	if p.x[1]>= - bc_width + h0
		p.ρ += p.Dρ*dt
		p.h+=p.Dh*dt
	end
	p.Dρ=0.0
	p.Dh=0.0
	p.P=c^2(p.ρ-rho0)
end

@inbounds function balance_of_momentum!(p::Particle, q::Particle, r::Float64)
	ker = q.m*rDwendland2(p.h,r)
	x_pq = p.x - q.x
	p.Du += - ker*(p.P/p.ρ^2 + q.P/q.ρ^2)*x_pq
	p.Du += 8.0*ker*μ/(p.ρ*q.ρ)*dot(p.u-q.u,x_pq)/(r*r + 0.0025*(p.h+q.h)^2)*x_pq
end

# (rescaled since nondimenzionalitaon) gravitational force
function gravity(p::Particle)
	f = RealVector(cyl_x - p.x[1], -p.x[2], 0.0) #CHECK BOUNDARIES
	absf2 = (cyl_x - p.x[1])^2 + p.x[2]^2
	return 0.3*U^2/absf2*f
end

function calculate_force(obstacle::Vector{Particle})::RealVector
	F = sum(p -> p.m*p.Du, obstacle)
	C = 2.0*F/(L_char*U_mean^2)
	return C
end


function accelerate!(p::Particle)
	if p.type == FLUID
		p.u += 0.5*(p.Du + gravity(p))*dt
	end
end

function move!(p::Particle)
	p.Du = VEC0
	if p.type == FLUID || p.type == INFLOW
		p.x += p.u*dt
	end
end

function main()
	sys = make_system()
		out = new_pvd_file("../../results/sph")
	save_frame!(out, sys, :u, :P, :ρ, :type)
	C_SPH = VEC0
	C_ref = RealVector(5.57953523384, 0.010618948146, 0.0)
	nsteps = Int64(round(t_end/dt))
	nsamples = 0
	obstacle = filter(p->p.type == OBSTACLE, sys. particles)

	#Stormer-Verlet scheme
	for k = 1:nsteps
	t = k*dt
	apply!(sys, accelerate!)
	apply!(sys,move!)
	add_new_particles!(sys)
	apply!(sys,p->set_inflow_speed!(p,t))
	create_cell_list!(sys)
	apply!(sys,balance_of_mass!)
	apply!(sys,balance_of_smoothing!)
	apply!(sys,set_pressure!)
	apply!(sys,balance_of_momentum!)
	apply!(sys,accelerate!)

	if t > t_measure
		nsamples += 1
		C_SPH += calculate_force(obstacle)
	end

	#save data at selected frames
	
	if (k % Int64(round(dt_frame/dt)) == 0)
		@show t
		println("# of particles = ", length(sys.particles))
		println("C_D = ", C_SPH[1]/nsamples)
		println("C_L = ", C_SPH[2]/nsamples)
		save_frame!(out,sys,:u,:P,:ρ,:type)
	end
	end
	save_pvd_file(out)
	println()
	C_SPH = C_SPH/nsamples
	relative_error = norm(C_SPH - C_ref)/norm(C_ref)
	@show C_SPH
	@show C_ref
	println("relative error = ",100*relative_error, "%")
end
end


