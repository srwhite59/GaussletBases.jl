#
# Built-in runtime gausslet family tables.
#
# The underlying ternary wavelet filters c_n_l_m are preserved separately in
# `src/foundation/internal/wavelet_filters.jl`. Those tables are kept as internal reference
# data and are not currently used by the runtime construction path, which works
# directly with the pre-folded Gaussian cf-style family coefficients below.
#
# The full original high-precision Gaussian family tables are preserved for
# reference in `src/foundation/internal/families_high_prec.jl`, which is intentionally not
# included at runtime. The literal tables below are the machine-significant
# runtime copies used by the package.
#
# These arrays store the Gaussian coefficients for the canonical unit-spacing
# gausslet families. The entries listed here are only the nonnegative-index
# coefficients:
#
#     c[0], c[1], c[2], ...
#
# where index k means the Gaussian centered k primitive steps to the right of
# the gausslet center on the standard primitive lattice. In this implementation
# the primitive lattice spacing is one third of the user-facing gausslet
# spacing, so a physical Gausslet with spacing s uses Gaussian centers at
# x0 + (s / 3) * k.
#
# The canonical family functions are symmetric, so the negative-index
# coefficients are identical:
#
#     c[-k] == c[k]
#
# The helper `_full_family_coefficients` reconstructs the full symmetric list
# in the order
#
#     c[-R], ..., c[-1], c[0], c[1], ..., c[R]
#
# before the physical normalization factor is applied. The literal tables kept
# here are trimmed after the last entry with `abs(c) >= 1e-17` so that routine
# runtime support/radius logic follows the machine-significant stencil extent.
#
const _G4_POSITIVE_COEFFICIENTS = [
    1.52094338883413275109172583,
    1.15198688060176029431495320,
    -4.121578440844901052168e-02,
    -3.518350208287448527978e-01,
    -1.010019297480388885759e-01,
    2.289702751566537666154e-02,
    1.032918136581714848590e-01,
    -6.595045046041941879288e-02,
    3.017750387011653094133e-02,
    -1.030745000089144217819e-02,
    7.910453058955299859401e-04,
    2.232218994277958114169e-03,
    -1.913705783241699047063e-03,
    4.147764295946750864539e-04,
    -2.664482195184813728403e-04,
    3.734200572766647243559e-04,
    -2.319952818105304654354e-04,
    1.476775358128409746882e-04,
    -8.621851217034304693814e-05,
    3.495889300086134155870e-05,
    -1.401220330813606501426e-05,
    5.513016180758649831381e-06,
    -1.948441653595394963664e-06,
    4.565350798358671832202e-07,
    -2.803855182868468349636e-08,
    1.443070503576741485997e-08,
    4.397652049654308419601e-09,
    -1.965108654598054564522e-08,
    7.321849369520241146679e-09,
    -2.797295407158631110794e-09,
    1.665991916369844328322e-09,
    -2.709159133014326613449e-10,
    -1.049012506043442573940e-16,
    -3.615732339546861214598e-17,
    -7.916167962323626117028e-17,
    6.334709799445793369837e-17,
    -1.650747532788728613654e-16,
    2.007762865687973142198e-17,
    7.138535990354872933046e-16,
    1.033906795812449835350e-15,
    6.432634309180230830752e-16,
    -9.062838621663574761853e-16,
    -1.262696549485762373383e-15,
    -9.523206294791629814401e-16,
    -3.270240392665979045608e-16,
    -1.797177561318589421132e-16,
    -3.234184294053198835407e-16,
    1.153806962312560707747e-16,
    1.608894792359630548052e-16,
    1.885620846240612466521e-16,
    -3.182871999678429334720e-17,
    -5.459394468633022544164e-17,
    1.302262083015463274936e-17,
    -1.113769110229414846667e-17,
    1.148067606639838693755e-17,
]

const _G6_POSITIVE_COEFFICIENTS = [
    1.6320153169995224225489856,
    9.397103630041332435839e-01,
    2.354725190493886190909e-01,
    -3.932915969820916853767e-01,
    -2.376673454608851175922e-01,
    5.831576834943676869344e-02,
    5.429701963071594240892e-02,
    9.069106956998456987046e-02,
    -7.949746043043603203087e-02,
    3.356771659557051094357e-02,
    -3.258494735636407271617e-02,
    2.091646467287704701552e-02,
    -8.924109329996287554403e-03,
    3.144555019068441655580e-03,
    9.010395318815981959527e-04,
    -1.967308103094176681476e-03,
    1.440596393244990703067e-03,
    -7.695482401317233024862e-04,
    3.759658131422559233916e-04,
    -2.245073291889746154811e-04,
    1.322445791679810922442e-04,
    -7.138943907965492324196e-05,
    3.760318789008913636748e-05,
    -1.724768833509916444374e-05,
    7.019700960891258102682e-06,
    -3.275498081933460801438e-06,
    1.796890045285305550907e-06,
    -9.806066668767915334843e-07,
    4.044561746194414819392e-07,
    -1.006787662132638448998e-07,
    3.066469025415046051690e-09,
    1.600821939088489475880e-08,
    -7.691392206875153690010e-09,
    1.128097317364325483630e-09,
    -5.559802460396609733200e-10,
    2.290763293397782836749e-10,
    2.621163237702449545631e-11,
    -1.102719521628479244614e-11,
    -7.838370192093010031594e-17,
    -1.234997204332030186369e-16,
    -7.970454835139829105445e-17,
    -3.063445999562898178587e-17,
    2.796470850225003431291e-18,
    1.174459295367946598974e-17,
    6.623304582443232581244e-18,
    2.675685919421163925781e-17,
    9.391236748443977391747e-18,
    7.328233360164191586098e-18,
    -1.202295003667544708803e-17,
]

const _G8_POSITIVE_COEFFICIENTS = [
    1.5512242410212684246375483,
    9.585766267806114012512e-01,
    2.755974865234243243094e-01,
    -3.706437697683526755368e-01,
    -2.738574549670301499200e-01,
    2.093254391784337841076e-03,
    9.612130190030550518733e-02,
    1.112426256003016418412e-01,
    -6.623030901422846365105e-02,
    9.887493110785662816227e-03,
    -4.534889648522558568253e-02,
    3.267289439583588510256e-02,
    -1.166767162605946941184e-02,
    1.005162978543936570301e-02,
    -3.806239844839114705785e-03,
    -6.200197386921517487869e-04,
    1.007968480511346241694e-03,
    -1.681911256702108575329e-03,
    1.624277534084707695334e-03,
    -1.020768071973996832202e-03,
    6.284265970578943384068e-04,
    -3.735202912357661972643e-04,
    2.137994097918106002165e-04,
    -1.250316997252872599305e-04,
    7.244665590074770173022e-05,
    -4.231932555891808261958e-05,
    2.434414435703396581952e-05,
    -1.360972529984790208670e-05,
    6.994902338082735531882e-06,
    -2.921899543042996029494e-06,
    1.065644088340260965975e-06,
    -4.808161652676369411090e-07,
    2.536341631796663455623e-07,
    -1.306164375680734825677e-07,
    6.677361120579429639122e-08,
    -3.240387408041427540822e-08,
    1.679860501900875408060e-08,
    -8.040021622607130142152e-09,
    2.294477138332905804072e-09,
    -3.780329828931665743108e-10,
    1.443246418284764107284e-10,
    -3.704777973953932068253e-11,
    -1.029455818217655444849e-11,
    3.903446665619265653570e-12,
    1.769136293405856591493e-15,
    5.862942313708565362075e-16,
    3.363992778417570441085e-16,
    4.394406239181485303604e-16,
    1.242792077969072606465e-16,
    1.713715623655891842818e-16,
    -1.127988850880008038227e-16,
    9.769064518041065457491e-17,
    -3.114072942981402874492e-17,
    2.840877720969843977197e-17,
    -9.260590600765293598290e-18,
    -3.419148087879178870035e-19,
    2.068599984733041312380e-17,
    -7.860507741040508116377e-19,
    1.620333603163795009613e-17,
    4.908272054347570784496e-18,
    9.874587413214869185149e-18,
    5.016680021696785194084e-18,
    1.585985229225840189964e-18,
    -2.597427713616134466442e-19,
    5.642893372989734293732e-18,
    1.281370053232421772934e-17,
    1.902363870214369084498e-17,
    1.060717518352508801304e-17,
]

const _G10_POSITIVE_COEFFICIENTS = [
    1.5055517020505458175378186,
    9.702917745805685979193e-01,
    2.926328324807071238756e-01,
    -3.512142100110780321069e-01,
    -2.954194232330311299941e-01,
    -2.823281051618899274489e-02,
    1.129386798833114250822e-01,
    1.258657434070511747635e-01,
    -5.198065226060147775539e-02,
    -7.974743722879026825699e-03,
    -5.386747594823527645927e-02,
    3.493470496207330740473e-02,
    -7.418200959410535572553e-03,
    1.429949018583579700979e-02,
    -6.722610137710927546244e-03,
    -1.156032446276761918177e-03,
    8.035403758097588199934e-04,
    -2.430216497610616591773e-03,
    3.103612065433395506966e-03,
    -2.170116504593984574267e-03,
    1.767321012791003880059e-03,
    -1.334272983387090844748e-03,
    8.354277446615439561910e-04,
    -5.459516855288107523432e-04,
    3.483231734138820904662e-04,
    -2.129490818657875048472e-04,
    1.337323810885673156417e-04,
    -8.221015176322931390863e-05,
    4.844766362697261749759e-05,
    -2.724068355502199928384e-05,
    1.509324932473009240463e-05,
    -8.307065435250142225273e-06,
    4.211475966057759796723e-06,
    -2.066097100216814474565e-06,
    1.037742077806785927616e-06,
    -4.686210682424503135172e-07,
    1.973494631802111533380e-07,
    -9.044220344774718893050e-08,
    4.224311047522120637286e-08,
    -2.181791384718947131743e-08,
    1.059181855970391643394e-08,
    -3.669514819333807560242e-09,
    1.622653646493201414082e-09,
    -9.374427895549122469843e-10,
    3.559067702491192703479e-10,
    -1.768586279192052484577e-10,
    1.047906223782958210261e-10,
    -2.447457368147987262506e-11,
    -2.194524405102682891303e-12,
    1.197201505901068297764e-12,
    -1.530899674454319138531e-14,
    -7.543897279554997408735e-15,
    -2.208019185359353528565e-14,
    1.584717459318284207702e-14,
    -4.727879652002295403613e-15,
    7.434251054962843773159e-15,
    -4.407987463381179475641e-15,
    4.411774979068626721140e-16,
    -3.121318877009549805487e-16,
    -9.519266397407364032047e-16,
    1.170983498192831482146e-15,
    -1.014258737385112569113e-15,
    6.820386364242393625549e-16,
    -6.661184971587495239378e-16,
    2.695243321165493890423e-16,
    -2.972262515993353668793e-16,
    6.359952705817730925186e-17,
    -1.297080120571458452891e-16,
    2.847319643198303340506e-17,
    -3.524889628185951808242e-17,
    3.179224115571396156061e-17,
    7.992260098344700264359e-18,
    2.921969118155358038266e-17,
    7.392231805430052866345e-18,
    1.984155312078279795498e-18,
    -1.531136694117216481443e-17,
]

const _POSITIVE_COEFFICIENTS = Dict(
    :G4 => _G4_POSITIVE_COEFFICIENTS,
    :G6 => _G6_POSITIVE_COEFFICIENTS,
    :G8 => _G8_POSITIVE_COEFFICIENTS,
    :G10 => _G10_POSITIVE_COEFFICIENTS,
)

function _positive_family_coefficients(name::Symbol)
    haskey(_POSITIVE_COEFFICIENTS, name) ||
        throw(ArgumentError("unknown gausslet family $(name); expected one of $(collect(keys(_POSITIVE_COEFFICIENTS)))"))
    return copy(_POSITIVE_COEFFICIENTS[name])
end

function _full_family_coefficients(positive_coefficients::AbstractVector{<:Real})
    length(positive_coefficients) > 0 || throw(ArgumentError("family coefficient list cannot be empty"))
    # Recover the full symmetric coefficient list from the stored k >= 0 data.
    tail = reverse(positive_coefficients[2:end])
    return vcat(tail, collect(Float64, positive_coefficients))
end

"""
    GaussletFamily(name)

A kind of gausslet, for example `GaussletFamily(:G10)`. Everywhere the name alone is enough, `:G10`. There are four kinds. A row of `:G4`
describes polynomials exactly up to degree 2, `:G6` up to degree 4, `:G8` up to 6 and `:G10` up to 8. The higher the number, the longer the
tails.
"""
struct GaussletFamily
    name::Symbol
    positive_coefficients::Vector{Float64}

    function GaussletFamily(name::Symbol)
        new(name, _positive_family_coefficients(name))
    end
end

function Base.show(io::IO, family::GaussletFamily)
    print(io, "GaussletFamily(", repr(family.name), ")")
end

"""
    Gausslet(family; center=0.0, spacing=1.0)

One gausslet. `g(x)` is its value. It is a fixed sum of Gaussians, see [`stencil`](@ref).

```julia
g = Gausslet(:G10; center = 1.0, spacing = 0.5)
g(1.0), derivative(g, 1.2), integral_weight(g)   # the integral is the root of the spacing
```
"""
struct Gausslet <: AbstractBasisFunction1D
    family::GaussletFamily
    center_value::Float64
    spacing::Float64

    function Gausslet(family::GaussletFamily, center::Real, spacing::Real)
        spacing_value = Float64(spacing)
        spacing_value > 0.0 || throw(ArgumentError("Gausslet requires spacing > 0"))
        new(family, Float64(center), spacing_value)
    end
end

Gausslet(family::Union{GaussletFamily, Symbol}; center::Real = 0.0, spacing::Real = 1.0) =
    Gausslet(family isa Symbol ? GaussletFamily(family) : family, center, spacing)

center(g::Gausslet) = g.center_value

function _gausslet_stencil_data(g::Gausslet)
    positive_coefficients = g.family.positive_coefficients
    coefficients_full = _full_family_coefficients(positive_coefficients)
    radius = length(positive_coefficients) - 1
    primitive_spacing = g.spacing / 3.0
    scale = 1.0 / sqrt(2.0 * pi * g.spacing)

    coefficients_scaled = Float64[scale * coefficient for coefficient in coefficients_full]
    primitive_list = AbstractPrimitiveFunction1D[
        Gaussian(center = g.center_value + primitive_spacing * offset, width = primitive_spacing)
        for offset in (-radius):radius
    ]

    return coefficients_scaled, primitive_list
end

function stencil(g::Gausslet)
    coefficients_scaled, primitive_list = _gausslet_stencil_data(g)
    return FunctionStencil(coefficients_scaled, primitive_list)
end

function derivative(g::Gausslet, x::Real; order::Int = 1)
    derivative_order = _check_nonnegative_order(order)
    derivative_order == 0 && return value(g, x)

    st = stencil(g)
    total = 0.0
    for i in eachindex(coefficients(st))
        total += coefficients(st)[i] * derivative(primitives(st)[i], x; order = derivative_order)
    end
    return total
end
