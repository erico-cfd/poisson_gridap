# GOOD MORNING WORLD !!!

using Gridap

# Malha simples num quadrado
model = CartesianDiscreteModel((0,1,0,1), (20,20))

# Espaço P2 com Dirichlet em toda a fronteira
reffe = ReferenceFE(lagrangian, Float64, 2)
V = TestFESpace(model, reffe; conformity=:H1, dirichlet_tags="boundary")
U = TrialFESpace(V, 0.0)   # valor Dirichlet = 0

# Dominio de integracao
Ω  = Triangulation(model)
dΩ = Measure(Ω, 4)         # grau de quadratura 4

# Forma bilinear e linear
a(u, v) = ∫( ∇(v) ⊙ ∇(u) )dΩ
l(v)    = ∫( v )dΩ

# Resolver
op = AffineFEOperator(a, l, U, V)
uh = solve(op)

# Sanity check
println("u_max = ", maximum(uh.free_values))

# salvar em vtk (n precisa)
writevtk(Ω, "poisson_test", cellfields=["u" => uh])
println("Salvo: poisson_test.vtu")
