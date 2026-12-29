# Draws docs/src/assets/gausslets.svg, the figure on the page of first steps: julia --project=. docs/gausslets_figure.jl
using GaussletBases

row = build_basis(UniformBasisSpec(:G10; xmin = -8.0, xmax = 8.0, spacing = 1.0))
stretched = build_basis(MappedUniformBasisSpec(:G10; count = 41, mapping = AsinhMapping(c = 0.2, s = 0.4)))

const WIDTH, HEIGHT, LEFT = 680, 150, 20

"One picture: the functions of `basis` with centers inside (-xmax, xmax), the ones at `strong` drawn thicker."
function picture(basis, xmax, strong, top, title)
    x = range(-xmax, xmax; length = 401)
    values = evaluate_basis(basis, collect(x))
    shown = findall(c -> abs(c) < xmax, centers(basis))
    scale = maximum(abs, values[:, shown])
    point(i, j) = string(round(LEFT + (WIDTH - 2LEFT) * (x[i] + xmax) / 2xmax; digits = 1), ",",
        round(top + 0.80HEIGHT - 0.62HEIGHT * values[i, j] / scale; digits = 1))
    # Where a function is flat and close to zero, the points in between are left out.
    kept(j) = [i for i in eachindex(x) if i in (1, length(x)) || maximum(abs, values[i-1:i+1, j]) > 0.002scale]
    lines = [string("<polyline fill=\"none\" stroke=\"", j in strong ? "#d9541e" : "#7f8fa6", "\" stroke-width=\"", j in strong ? 2.2 : 0.9,
        "\" points=\"", join((point(i, j) for i in kept(j)), " "), "\"/>") for j in sort(shown; by = in(strong))]
    label = "<text x=\"$LEFT\" y=\"$(top + 16)\" font-family=\"sans-serif\" font-size=\"14\" fill=\"#7f8fa6\">$title</text>"
    return join([label; lines], "\n")
end

nearest(basis, position) = argmin(abs.(centers(basis) .- position))
open(joinpath(@__DIR__, "src", "assets", "gausslets.svg"), "w") do io
    println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 $WIDTH $(2HEIGHT)\">")
    println(io, picture(row, 5.0, [nearest(row, 0.0)], 0, "A row of gausslets, all the same. Each one is orthogonal to all others."))
    println(io, picture(stretched, 5.0, [nearest(stretched, 0.0), nearest(stretched, 2.5)], HEIGHT,
        "Around a nucleus, in the middle, the row is stretched. The functions stay orthogonal."))
    println(io, "</svg>")
end
