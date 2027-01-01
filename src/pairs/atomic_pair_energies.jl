# The energies of all pairs of electrons in the atoms He to Ne and in the ion H⁻, for a complete basis, in microhartree. One line for each type of pair:
# atom, spins (os: opposite, first orbital up; up; down; both: up-up and down-down together), the two orbitals, how many such pairs, energy of one, uncertainty.
const _ATOMIC_PAIR_TABLE = """
H-  os    1s 1s   1  -39821.28  0
He  os    1s 1s   1  -42044.38  0
Li  os    1s 1s   1  -42846.98  0.03
Li  os    2s 1s   1   -1822.26  0.01
Li  up    1s 2s   1    -711.49  0.01
Be  os    1s 1s   1  -42674.82  0.05
Be  os    2s 2s   1  -46143.70  0.15
Be  os    1s 2s   2   -2260.85  0.02
Be  both  1s 2s   2    -867.15  0.01
B   os    1s 1s   1  -42653.68  0.03
B   os    1s 2s   1   -2493.91  0.04
B   os    h 1s    2   -2092.30  0.08
B   os    h 2s    2  -38619.32  1.37
B   down  1s 2s   1    -955.54  0.01
B   up    1s h    2   -1023.69  0.01
B   up    h h     1   -5484.19  0.31
C   os    1s 1s   1  -42467.88  0.03
C   os    1s 2s   1   -2530.97  0.02
C   os    h 1s    3   -2180.93  0.04
C   os    h 2s    3  -30933.73  0.49
C   down  1s 2s   1    -991.95  0.01
C   up    1s h    3   -1166.92  0.02
C   up    h h     3   -6178.48  0.06
N   os    1s 1s   1  -42173.29  0.03
N   os    1s 2s   1   -2485.04  0.02
N   os    t 1s    4   -2276.62  0.03
N   os    t 2s    4  -23686.15  0.49
N   down  1s 2s   1   -1009.45  0.01
N   up    1s t    4   -1259.83  0.01
N   up    t t     6   -6525.15  0.01
O   os    1s 1s   1  -41855.62  0.03
O   os    1s h    2   -2208.67  0.06
O   os    t 1s    4   -2331.26  0.04
O   os    t h     8  -19584.27  0.61
O   down  1s h    2   -1185.37  0.01
O   up    1s t    4   -1318.01  0.01
O   down  h h     1   -6359.11  0.28
O   up    t t     6   -6797.97  0.01
F   os    1s 1s   1  -41501.02  0.03
F   os    1s h    3   -2210.83  0.04
F   os    t 1s    4   -2309.69  0.04
F   os    t h    12  -17832.44  1.04
F   down  1s h    3   -1297.22  0.02
F   up    1s t    4   -1348.41  0.01
F   down  h h     3   -7054.32  0.03
F   up    t t     6   -7065.16  0.01
Ne  os    1s 1s   1  -41115.95  0.03
Ne  os    1s t    8   -2247.70  0.04
Ne  os    t t    12  -12157.43  0.45
Ne  os    t t'    4  -30378.76  1.44
Ne  both  1s t    8   -1364.69  0.01
Ne  both  t t    12   -7324.56  0.02
"""

# The Hartree-Fock limits that belong to them, in hartree: unrestricted for Li and for B to F, with the p electrons as in the description below.
const _ATOMIC_HARTREE_FOCK_LIMITS = Dict("H-" => -0.487929734, "He" => -2.861679996, "Li" => -7.432750921, "Be" => -14.573023168, "B" => -24.533158458,
    "C" => -37.693740387, "N" => -54.404548303, "O" => -74.818980157, "F" => -99.416306021, "Ne" => -128.547098109)

"""
    atomic_pair_energies(symbol)

The energies of the pairs of electrons in an atom from He to Ne, or in the ion `"H-"`, in a complete basis and in hartree. They are the references for
[`fit_onsite_pair_correction`](@ref) and [`atomic_pair_correction`](@ref). The result has the fields

- `core` and `valence`: the energy of the 1s² pair, and the sum over all pairs of two valence electrons with opposite spins;
- `opposite` and `parallel`: the sums over all pairs with opposite and with parallel spins;
- `hartree_fock`: the Hartree–Fock energy to which they belong;
- `pairs`: each type of pair with `spins` (`:opposite`, `:up`, `:down`, or `:both` for the pairs with parallel spins of a closed shell), the `orbitals`, for opposite
  spins the one with spin up first, the number of such pairs (`count`), the `energy` of one, and its `uncertainty`.

```julia
beryllium = atomic_pair_energies("Be")
references = [beryllium.core, beryllium.valence]
```

He, Be, Ne and the ion H⁻ are closed shells. The others are unrestricted Hartree–Fock states with all unpaired electrons up: in B the electron in `p_z`, in C those in `p_x` and `p_y`, in O the
down-spin p electron in `p_z`, and in F those in `p_x` and `p_y`. The valence orbitals are localized from B on: `h` stands for sp hybrids (B, O) or sp² hybrids (C, F), `t` for
the four sp³ hybrids, and `t t'` in Ne for the two electrons in the same one. For O and F `t h` and `t t` are averages.
"""
function atomic_pair_energies(symbol::AbstractString)
    haskey(_ATOMIC_HARTREE_FOCK_LIMITS, symbol) || throw(ArgumentError("there are pair energies for H- and for He to Ne, but not for \"$symbol\""))
    lines = [split(line) for line in split(_ATOMIC_PAIR_TABLE, '\n'; keepempty = false) if first(split(line)) == symbol]
    spins = Dict("os" => :opposite, "up" => :up, "down" => :down, "both" => :both)
    pairs = [(; spins = spins[line[2]], orbitals = (String(line[3]), String(line[4])), count = parse(Int, line[5]),
        energy = parse(Float64, line[6]) * 1.0e-6, uncertainty = parse(Float64, line[7]) * 1.0e-6) for line in lines]
    total(chosen) = sum((pair.count * pair.energy for pair in pairs if chosen(pair)); init = 0.0)
    return (; core = total(pair -> pair.orbitals == ("1s", "1s")), valence = total(pair -> pair.spins == :opposite && !("1s" in pair.orbitals)),
        opposite = total(pair -> pair.spins == :opposite), parallel = total(pair -> pair.spins != :opposite), hartree_fock = _ATOMIC_HARTREE_FOCK_LIMITS[symbol], pairs)
end
