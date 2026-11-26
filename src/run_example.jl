@isdefined(FactorGraph)                || include(string(@__DIR__, "/factor_graph.jl"))
@isdefined(ParfactorGraph)             || include(string(@__DIR__, "/parfactor_graph.jl"))
@isdefined(advanced_color_passing!)    || include(string(@__DIR__, "/advanced_color_passing.jl"))
@isdefined(groups_to_pfg)              || include(string(@__DIR__, "/fg_to_pfg.jl"))
@isdefined(model_to_blog)              || include(string(@__DIR__, "/blog_parser.jl"))

function run_simple_crv_example()
	a = DiscreteRV("A")
	b = DiscreteRV("B")

	p = [
		([true,  true],  1),
		([true,  false], 2),
		([false, true],  2),
		([false, false], 3)
	]
	f = DiscreteFactor("f", [a, b], p)

	fg = FactorGraph()
	add_rv!(fg, a)
	add_rv!(fg, b)
	add_factor!(fg, f)
	add_edge!(fg, a, f)
	add_edge!(fg, b, f)

	@info "Running advanced_color_passing!..."
	node_cols, factor_cols, commutatives, hists = advanced_color_passing!(fg)
	pfg2, _ = groups_to_pfg(fg, node_cols, factor_cols, commutatives, hists)
	model_to_blog(pfg2)
end


@info "==> Running simple CRV example..."
run_simple_crv_example()