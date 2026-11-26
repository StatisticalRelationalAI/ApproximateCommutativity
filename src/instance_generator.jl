using Dates, Random

@isdefined(FactorGraph)  || include(string(@__DIR__, "/factor_graph.jl"))
@isdefined(gen_randpots) || include(string(@__DIR__, "/helper.jl"))
@isdefined(Query)        || include(string(@__DIR__, "/queries.jl"))
@isdefined(save_to_file) || include(string(@__DIR__, "/helper.jl"))

"""
	run_generation(
		output_dir=string(@__DIR__, "/../instances/input/"),
		seed=123;
		epsilons = [0.001, 0.01, 0.1]
	)

Run the instance generation procedure to generate the instances.

For every value `eps` in `epsilons`, one instance per `(dom_size, k)`
combination is produced. The deviation in commutative potentials of the
resulting factor graph is bounded by a factor of `1 + eps`, and the value
is encoded in the filename as `eps=ZZZZ`, where `ZZZZ` is
`round(Int, 1000 * eps)` zero-padded to four digits (so `eps=0000`
corresponds to strict commutativity, `eps=0001` to `eps = 0.001`,
`eps=0010` to `eps = 0.01`, `eps=0100` to `eps = 0.1`, and so on).
"""
function run_generation(
	output_dir=string(@__DIR__, "/../instances/input/"),
	seed=123;
	epsilons = [0.001, 0.01, 0.1]
)
	Random.seed!(seed)

	dom_sizes = [2, 4, 8, 12, 16, 20]
	n_commutative = [1, 3, 7]

	for eps in epsilons
		eps_str = lpad(round(Int, 1000 * eps), 4, "0")
		for dom_size in dom_sizes
			d_str = lpad(dom_size, 2, "0")
			for k in n_commutative
				@info "Generating k-employee model with k=$k, d=$dom_size, eps=$eps..."
				fg, queries = gen_employee_k(k, dom_size, seed; epsilon=eps)
				k_str = lpad(k, 2, "0")
				save_to_file(
					(fg, queries),
					string(output_dir, "employee-k=$k_str-d=$d_str-eps=$eps_str.ser")
				)
			end
		end

		for d1 in dom_sizes
			d2 = round(Int, log2(d1))
			d1_str = lpad(d1, 2, "0")
			d2_str = lpad(d2, 2, "0")
			for k in n_commutative
				@info "Generating k-epid model with k=$k, d1=$d1_str, d2=$d2_str, eps=$eps..."
				fg, queries = gen_epid_k(d1, d2, k, seed; epsilon=eps)
				k_str = lpad(k, 2, "0")
				save_to_file(
					(fg, queries),
					string(output_dir, "epid-k=$k_str-d1=$d1_str-d2=$d2_str-eps=$eps_str.ser")
				)
			end
		end
	end
end

"""
	gen_employee(dom_size::Int, seed::Int=123; epsilon::Float64=0.0)::Tuple{FactorGraph, Vector{Query}}

Generate the employee example with the given domain size for employees.
The optional `epsilon` controls the maximum deviation of commutative
potentials (see `gen_commutative_randpots`); `epsilon = 0.0` reproduces
the strictly commutative original.
"""
function gen_employee(
	dom_size::Int,
	seed::Int=123;
	epsilon::Float64=0.0
)::Tuple{FactorGraph, Vector{Query}}
	@assert dom_size > 0

	Random.seed!(seed)
	fg = FactorGraph()

	rev = DiscreteRV("Rev")
	add_rv!(fg, rev)

	r = [true, false] # All random variables are Boolean
	p1 = gen_randpots([r], 0)
	p2 = gen_randpots([r, r, r], 1)
	p3 = gen_commutative_randpots(fill(r, dom_size+1), [i for i in 1:dom_size], 2; epsilon=epsilon)
	coms = Vector{DiscreteRV}(undef, dom_size)
	for i in 1:dom_size
		com = DiscreteRV("Com.$i")
		coms[i] = com
		sal = DiscreteRV("Sal.$i")
		add_rv!(fg, com)
		add_rv!(fg, sal)

		f_com = DiscreteFactor("f_com$i", [com], p1)
		add_factor!(fg, f_com)
		add_edge!(fg, com, f_com)

		f_sal = DiscreteFactor("f_sal$i", [com, rev, sal], p2)
		add_factor!(fg, f_sal)
		add_edge!(fg, com, f_sal)
		add_edge!(fg, rev, f_sal)
		add_edge!(fg, sal, f_sal)
	end

	f_rev = DiscreteFactor("f_rev", [coms..., rev], p3)
	add_factor!(fg, f_rev)
	for com in coms
		add_edge!(fg, com, f_rev)
	end
	add_edge!(fg, rev, f_rev)

	queries = [Query("Rev"), Query("Sal.1", Dict("Rev" => true))]

	return fg, queries
end

"""
	gen_employee_k(k::Int, dom_size::Int, seed::Int=123; epsilon::Float64=0.0)::Tuple{FactorGraph, Vector{Query}}

Generate a model with `k` commutative factors using the employee example as
a foundation.
The domain size of the employees is `dom_size`. The optional `epsilon`
parameter controls the maximum deviation of commutative potentials
(see `gen_commutative_randpots`).
"""
function gen_employee_k(
	k::Int,
	dom_size::Int,
	seed::Int=123;
	epsilon::Float64=0.0
)::Tuple{FactorGraph, Vector{Query}}
	@assert dom_size > 0 && k > 0

	k == 1 && return gen_employee(dom_size, seed; epsilon=epsilon)

	Random.seed!(seed)
	fg = FactorGraph()

	last_rev = DiscreteRV("Rev.1")
	add_rv!(fg, last_rev)

	r = [true, false] # All random variables are Boolean
	p1 = gen_randpots([r], 0)
	p2 = gen_commutative_randpots(fill(r, dom_size+1), [i for i in 1:dom_size], 1; epsilon=epsilon)
	p3 = gen_randpots([r, r], 2)
	coms = Vector{DiscreteRV}(undef, dom_size)
	for i in 1:dom_size
		com = DiscreteRV("Com.$i")
		coms[i] = com
		add_rv!(fg, com)

		f_com = DiscreteFactor("f_com$i", [com], p1)
		add_factor!(fg, f_com)
		add_edge!(fg, com, f_com)
	end

	f_rev = DiscreteFactor("f_rev1", [coms..., last_rev], p2)
	add_factor!(fg, f_rev)
	for com in coms
		add_edge!(fg, com, f_rev)
	end
	add_edge!(fg, last_rev, f_rev)

	for l in 2:k
		sals = Vector{DiscreteRV}(undef, dom_size)
		for i in 1:dom_size
			sal = DiscreteRV("Sal.$l-$i")
			sals[i] = sal
			add_rv!(fg, sal)

			f_sal = DiscreteFactor("f_sal$l-$i", [last_rev, sal], p3)
			add_factor!(fg, f_sal)
			add_edge!(fg, last_rev, f_sal)
			add_edge!(fg, sal, f_sal)
		end

		last_rev = DiscreteRV("Rev.$l")
		add_rv!(fg, last_rev)
		f_rev = DiscreteFactor("f_rev$l", [sals..., last_rev], p2)
		add_factor!(fg, f_rev)
		for sal in sals
			add_edge!(fg, sal, f_rev)
		end
		add_edge!(fg, last_rev, f_rev)
	end

	queries = [Query("Rev.1"), Query("Com.1", Dict("Rev.1" => true))]

	return fg, queries
end

"""
	gen_epid_k(d1::Int, d2::Int, k::Int, seed::Int=123; epsilon::Float64=0.0)::Tuple{FactorGraph, Vector{Query}}

Generate the epid example with the given domain sizes for people (`d1`) and
medications (`d2`) and `k` extra commutative factors. The optional
`epsilon` parameter controls the maximum deviation of commutative
potentials (see `gen_commutative_randpots`).
"""
function gen_epid_k(
	d1::Int,
	d2::Int,
	k::Int,
	seed::Int=123;
	epsilon::Float64=0.0
)::Tuple{FactorGraph, Vector{Query}}
	@assert d1 > 0 && d2 > 0 && k > 0

	Random.seed!(seed)
	fg = FactorGraph()

	r = [true, false] # All random variables are Boolean
	p0 = gen_randpots([r], 0)
	p1 = gen_randpots([r, r, r], 1)
	p2 = gen_randpots([r, r, r], 2)
	p3 = gen_commutative_randpots(fill(r, d1 + 1), [i for i in 1:d1], 3; epsilon=epsilon)

	epid = DiscreteRV("Epid")
	f0 = DiscreteFactor("f0", [epid], p0)
	add_rv!(fg, epid)
	add_factor!(fg, f0)
	add_edge!(fg, epid, f0)

	com_rvs = Vector{DiscreteRV}(undef, d1)
	for i in 1:d1
		travel = DiscreteRV("Travel.$i")
		sick = DiscreteRV("Sick.$i")
		com_rvs[i] = sick
		add_rv!(fg, travel)
		add_rv!(fg, sick)
		f1 = DiscreteFactor("f1_$i", [travel, sick, epid], p1)
		add_factor!(fg, f1)
		add_edge!(fg, travel, f1)
		add_edge!(fg, sick, f1)
		add_edge!(fg, epid, f1)
		for j in 1:d2
			treat = DiscreteRV("Treat.$i-$j")
			add_rv!(fg, treat)
			f2 = DiscreteFactor("f2_$i-$j", [sick, epid, treat], p2)
			add_factor!(fg, f2)
			add_edge!(fg, sick, f2)
			add_edge!(fg, epid, f2)
			add_edge!(fg, treat, f2)
		end
	end

	last_com = DiscreteRV("R.1")
	for l in 1:k
		if l % 2 == 0
			com_rvs = [DiscreteRV("S$l.$i") for i in 1:d1]
			for rv in com_rvs
				add_rv!(fg, rv)
			end
		else
			last_com = DiscreteRV("R.$l")
			add_rv!(fg, last_com)
		end
		f = DiscreteFactor("f3_$l", [com_rvs..., last_com], p3)
		add_factor!(fg, f)
		for rv in com_rvs
			add_edge!(fg, rv, f)
		end
		add_edge!(fg, last_com, f)
	end

	queries = [Query("Travel.1"), Query("Treat.1-1")]

	return fg, queries
end

"""
	gen_epid(d1::Int, d2::Int, seed::Int=123)::Tuple{FactorGraph, Vector{Query}}

Generate the epid example with the given domain sizes for people (`d1`) and
medications (`d2`).
"""
function gen_epid(
	d1::Int,
	d2::Int,
	seed::Int=123
)::Tuple{FactorGraph, Vector{Query}}
	@assert d1 > 0 && d2 > 0

	Random.seed!(seed)
	fg = FactorGraph()

	r = [true, false] # All random variables are Boolean
	p0 = gen_randpots([r], 0)
	p1 = gen_randpots([r, r, r], 1)
	p2 = gen_randpots([r, r, r], 2)

	epid = DiscreteRV("Epid")
	f0 = DiscreteFactor("f0", [epid], p0)
	add_rv!(fg, epid)
	add_factor!(fg, f0)
	add_edge!(fg, epid, f0)

	for i in 1:d1
		travel = DiscreteRV("Travel.$i")
		sick = DiscreteRV("Sick.$i")
		add_rv!(fg, travel)
		add_rv!(fg, sick)
		f1 = DiscreteFactor("f1_$i", [travel, sick, epid], p1)
		add_factor!(fg, f1)
		add_edge!(fg, travel, f1)
		add_edge!(fg, sick, f1)
		add_edge!(fg, epid, f1)
		for j in 1:d2
			treat = DiscreteRV("Treat.$i-$j")
			add_rv!(fg, treat)
			f2 = DiscreteFactor("f2_$i-$j", [sick, epid, treat], p2)
			add_factor!(fg, f2)
			add_edge!(fg, sick, f2)
			add_edge!(fg, epid, f2)
			add_edge!(fg, treat, f2)
		end
	end

	queries = [Query("Travel.1"), Query("Treat.1-1")]

	return fg, queries
end


### Entry point ###
start = Dates.now()

run_generation(string(@__DIR__, "/../instances/input/"))

@info "=> Start:      $start"
@info "=> End:        $(Dates.now())"
@info "=> Total time: $(Dates.now() - start)"