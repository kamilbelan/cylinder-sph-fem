module cylinder

using SmoothedParticles

#geometry

const dom_length = 2.2 	#length of the domain
const dom_width = 0.41 	#width of the domain
const cyl_x = 0.2 	#x coordinate of the cylinder's center
const cyl_4 = 0.005 	#y coordinate of the cylinder's center
const cyl_r = 5e-2 	#radius of the cylinder

#particle size

const N = 40 	#"fineness" parameter of the simulation
const dr = 2.0*pi*r/N	 #number of particles that form the circumference of the cylinder
const h=2.4*dr 	#a heuristic choice
const bc_width = 6*dr	 #a heuristic choice

#fluid parameters

const U = 0.3 	#(maximum) inflow velocity
const rho0 = 1.0 	#referential density of the fluid
const c = 20.0*U 	#numerical speed of sound; a heuristic choice
const ν = 1.0e-3 	#kinematic viscosity
const μ = 0.1*h*c 	#parameter for pressure stabilization

#temporal parameters
const dt = 0.1*h/c 	#time step
const t_end = 20.0 	#end of the simulation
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
	type::Float64	#particle type

	function Particle(x::RealVector, type::Float64)
		obj = new(x,VEC0,VEC0, rho0, 0.0, rho0*dr^2, 0.0, FLUID)
	end
end

#create the system
function make_system()
	domain = Rectangle(-bc_width, -dom_width/2 - bc_width, dom_length+bc_width, dom_width/2+bc_width)
	sys = ParticleSystem(Particle, domain, h)
	import_partices!(sys, "cylinder.vtp", x -> Particle(x))
	return sys
end

#set proper inflow profile

function set_inflow_speed!(p::Particle, t::Float64)
	if p.type == INFLOW
		s = min(1.0, t/t_acc)
		v1 = s*U*(1.0 - (2.0*p.x[2]/dom_width)^2)
		p.u = v1*VECX
	end
end
