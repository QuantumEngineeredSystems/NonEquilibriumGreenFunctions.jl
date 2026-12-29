"""
    FermionAlgebra <: SecondQuantizedAlgebra.OpAlgebra

Canonical fermionic operator algebra with anticommutation normal ordering and odd parity
grading across distinct sites.

See also [`FermionSpace`](@ref), [`FermionDestroy`](@ref), [`FermionCreate`](@ref).
"""
struct FermionAlgebra <: SQA.OpAlgebra end

"""
    FERMION_DESTROY

`SecondQuantizedAlgebra.OpKind` identifying a fermionic annihilation operator in
[`FermionAlgebra`](@ref).

See also [`FERMION_CREATE`](@ref), [`is_fermion_destroy`](@ref).
"""
const FERMION_DESTROY = SQA.OpKind(FermionAlgebra, 0)

"""
    FERMION_CREATE

`SecondQuantizedAlgebra.OpKind` identifying a fermionic creation operator in
[`FermionAlgebra`](@ref).

See also [`FERMION_DESTROY`](@ref), [`is_fermion_create`](@ref).
"""
const FERMION_CREATE = SQA.OpKind(FermionAlgebra, 1)

"""
    FermionAlgebras

Algebra union `Union{SecondQuantizedAlgebra.BuiltinAlgebras, FermionAlgebra}` used as the
type parameter of expressions containing fermionic and built-in operators.

See also [`FermionAlgebra`](@ref).
"""
const FermionAlgebras = Union{SQA.BuiltinAlgebras, FermionAlgebra}

"""
    FermionSpace(name::Symbol) <: SecondQuantizedAlgebra.HilbertSpace

Hilbert space of a fermionic mode, home of [`FermionDestroy`](@ref) and
[`FermionCreate`](@ref). The `name` must be a `Symbol` and is used as a display label.

See also [`FermionAlgebra`](@ref), [`FermionDestroy`](@ref), [`FermionCreate`](@ref).
"""
struct FermionSpace <: SQA.HilbertSpace
    name::Symbol
end

function FermionSpace(name::AbstractString)
    throw(ArgumentError("name must be a `Symbol`, not a `String`; use `:$name` instead of `\"$name\"`"))
end

SQA.space_algebra(::Type{FermionSpace}) = FermionAlgebra

"""
    FermionDestroy(h::SecondQuantizedAlgebra.HilbertSpace, name::Symbol, aon::Int = 0)

Annihilation operator of the fermionic mode `name` acting on `h`.

The operator ``d`` satisfies ``\\{d, d^\\dagger\\} = 1`` and ``d^2 = 0``, with products
brought into normal order. Modes with different names or on different subsystems
anticommute. On a `ProductSpace`, `aon` selects the [`FermionSpace`](@ref) factor and
defaults to the unique [`FermionSpace`](@ref) factor when `aon == 0`.

See also [`FermionCreate`](@ref), [`FermionSpace`](@ref), [`is_fermion_destroy`](@ref).
"""
function FermionDestroy(h::SQA.HilbertSpace, name::Symbol, aon::Int = 0)
    return SQA.Op(FermionSpace, h, FERMION_DESTROY, name, aon)
end
function FermionDestroy(h::SQA.HilbertSpace, name::AbstractString, aon::Int = 0)
    return SQA.Op(FermionSpace, h, FERMION_DESTROY, name, aon)
end

"""
    FermionCreate(h::SecondQuantizedAlgebra.HilbertSpace, name::Symbol, aon::Int = 0)

Creation operator of the fermionic mode `name` acting on `h`.

The operator ``d^\\dagger`` is the adjoint of [`FermionDestroy`](@ref), usually written
as `d'`. On a `ProductSpace`, `aon` selects the [`FermionSpace`](@ref) factor and defaults
to the unique [`FermionSpace`](@ref) factor when `aon == 0`.

See also [`FermionDestroy`](@ref), [`FermionSpace`](@ref), [`is_fermion_create`](@ref).
"""
function FermionCreate(h::SQA.HilbertSpace, name::Symbol, aon::Int = 0)
    return SQA.Op(FermionSpace, h, FERMION_CREATE, name, aon)
end
function FermionCreate(h::SQA.HilbertSpace, name::AbstractString, aon::Int = 0)
    return SQA.Op(FermionSpace, h, FERMION_CREATE, name, aon)
end

"""
    is_fermion_destroy(o::SecondQuantizedAlgebra.Op) -> Bool

Return `true` when `o` is a fermionic annihilation operator constructed with
[`FermionDestroy`](@ref).

See also [`is_fermion_create`](@ref), [`FERMION_DESTROY`](@ref).
"""
is_fermion_destroy(o::SQA.Op) = SQA.optype(o) === FERMION_DESTROY

"""
    is_fermion_create(o::SecondQuantizedAlgebra.Op) -> Bool

Return `true` when `o` is a fermionic creation operator constructed with
[`FermionCreate`](@ref) or the adjoint of [`FermionDestroy`](@ref).

See also [`is_fermion_destroy`](@ref), [`FERMION_CREATE`](@ref).
"""
is_fermion_create(o::SQA.Op) = SQA.optype(o) === FERMION_CREATE

function SQA.adjoint_rule(::FermionAlgebra, o::SQA.Op)
    return SQA.with_kind(o, is_fermion_destroy(o) ? FERMION_CREATE : FERMION_DESTROY)
end

SQA.is_odd(::FermionAlgebra, ::SQA.Op) = true

function SQA.product_rule(::FermionAlgebra, a::SQA.Op, b::SQA.Op)
    SQA.optype(a) === SQA.optype(b) && return SQA.contract(0)
    SQA.optype(a) === FERMION_DESTROY && return SQA.anticommute(1)
    return SQA.keep()
end

function SQA.show_rule(::FermionAlgebra, io::IO, o::SQA.Op)
    is_fermion_create(o) && write(io, "'")
    return nothing
end

function SQA.latex_rule(::FermionAlgebra, o::SQA.Op, name::String, suffix::String)
    return is_fermion_create(o) ? "$(name)$(suffix)^{\\dagger}" : "$(name)$(suffix)"
end

function SQA.fundamental_operators(h::FermionSpace; names::AbstractVector = Symbol[])
    name = isempty(names) ? :c : only(names)
    return SQA.Op{FermionAlgebras}[FermionDestroy(h, name)]
end

function SQA.generator_basis(::FermionAlgebra, o::SQA.Op)
    d = is_fermion_create(o) ? SQA.with_kind(o, FERMION_DESTROY) : o
    return [d, SQA.with_kind(d, FERMION_CREATE)]
end
