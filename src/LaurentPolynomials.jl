"""
This  package  implements  univariate  Laurent  polynomials, and univariate
rational  fractions. The  coefficients can  be in  any ring  (possibly even
non-commutative, like `Matrix{Int}`).

The  initial  motivation  in  2018  was  to  have  an  easy way to port GAP
polynomials  to  Julia.  The  reasons  for  still having my own package are
multiple:

  - I need my  polynomials to  behave  well  when the coefficients are in a
    ring,  in which  case I use pseudo-division and subresultant gcd.
  - I need my polynomials to  work as well as possible with coefficients of
    type  `T` where the elements  have a `zero` method  but `T` itself does
    not  have one, because `T` does  not contain the necessary information.
    An  example is modular arithmetic with  a `BigInt` modulus which cannot
    be  part of the  type. For this  reason the `zero`  polynomial does not
    have  an empty list of coefficients,  but a  list containing an element
    equal  to zero, so it is  always possible to get a  zero of type T from
    the zero polynomial.
  - Often  my polynomials  are several  times  faster  than  those  in  the
    `Polynomials`  package.  In  addition,  the  interface  is  simple  and
    flexible.
  - finally, `LaurentPolynomials` is designed to work with `PuiseuxPolynomials`.

The  only package this  package depends on  is `LinearAlgebra`, through the
use of the `exactdiv` function.

Laurent  polynomials are of the parametric  type `Pol{T}`, where `T` is the
type  of  the  coefficients.  They  are  constructed  by giving a vector of
coefficients  of type `T`, and a valuation, an `Int`; see [`Pol`](@ref). We
call true polynomials those whose valuation is `≥0`.

There  is  a  "current  variable  name"  (a  `Symbol`)  which  is used when
printiing  polynomials nicely at the repl or  in IJulia or Pluto. This name
can  be  changed  globally,  or  just  for  printing a specific polynomial.
However, polynomials do not individually record which symbol they should be
printed with.

# Examples
```julia-repl
julia> Pol(:q) # define the symbol used for printing and return Pol([1],1)
Pol{Int64}: q

julia> @Pol q  # same as q=Pol(:q)  useful to start a session with polynomials
Pol{Int64}: q

julia> Pol([1,2]) # the valuation is taken to be 0 if omitted
Pol{Int64}: 2q+1

julia> 2q+1       # the same polynomial
Pol{Int64}: 2q+1

julia> Pol()   # omitting all arguments gives Pol([1],1)
Pol{Int64}: q

julia> p=Pol([1,2,1],-1) # here the valuation is specified to be -1
Pol{Int64}: q+2+q⁻¹

julia> q+2+q^-1 # the same polynomial
Pol{Int64}: q+2+q⁻¹

julia> print(p) # for basic printing give an output which Julia can read
\u200BPol([1, 2, 1],-1)

# change the variable used for printing just this time
julia> print(IOContext(stdout,:limit=>true,:varname=>"x"),p)
\u200Bx+2+x⁻¹

julia> print(IOContext(stdout,:TeX=>true),p) # TeXable output (used in Pluto, IJulia)
\u200Bq+2+q^{-1}
```

A  polynomial can be  taken apart with  the functions `valuation`, `degree`
and `getindex`; `p[i]` returns the coefficient of degree `i` of `p`.

```julia-repl
julia> valuation(p),degree(p)
(-1, 1)

julia> p[0], p[1], p[-1], p[10]
(2, 1, 1, 0)

julia> p[valuation(p):degree(p)]
3-element Vector{Int64}:
 1
 2
 1

julia> p[begin:end]  # the same as the above line
3-element Vector{Int64}:
 1
 2
 1

julia> coefficients(p)  # the same again
3-element Vector{Int64}:
 1
 2
 1
```

The coefficients of a polynomial can come from any ring:

```julia-repl
julia> h=Pol([[1 1;0 1],[1 0; 0 1]])
Pol{Matrix{Int64}}: [1 0; 0 1]q+[1 1; 0 1]

julia> h^3
Pol{Matrix{Int64}}: [1 0; 0 1]q³+[3 3; 0 3]q²+[3 6; 0 3]q+[1 3; 0 1]
```

```julia-repl
julia> Pol(1) # convert a number to a scalar polynomial
Pol{Int64}: 1

julia> convert(Pol{Int},1) # the same thing
Pol{Int64}: 1
```
A  polynomial  is  a  *scalar*  if  its  valuation  and degree are `0`. The
`scalar` function  returns the constant coefficient  if the polynomial is a
scalar, and `nothing` otherwise.

```julia-repl
julia> scalar(Pol(1))
1

julia> convert(Int,Pol(1)) # the same thing
1

julia> Int(Pol(1))         # the same thing
1

julia> scalar(q+1) # nothing; convert would give an error
```

In arrays `Pol{T}` of different types `T` are promoted to the same type `T`
(if  the  `T`  involved  have  a  promotion)  and a number is promoted to a
polynomial.

Usual  arithmetic (`+`, `-`,  `*`, `^`, `/`,  `//`, `one`, `isone`, `zero`,
`iszero`,  `==`) works. Objects  of type `<:Number`  or of type  `T` for a
`Pol{T}`   are  considered  as   scalars  for  scalar   operations  on  the
coefficients.

```julia-repl
julia> derivative(p)
Pol{Int64}: 1-q⁻²

julia> p=(q+1)^2
Pol{Int64}: q²+2q+1

julia> p/2
Pol{Float64}: 0.5q²+1.0q+0.5

julia> p//2
Pol{Rational{Int64}}: (1//2)q²+q+1//2

julia> p(1//2) # value of p at 1//2
9//4

julia> p(0.5)
2.25

julia> Pol([1,2,3],[2.0,1.0,3.0])  # Interpolation: find p taking values [2.0,1.0,3.0] at [1,2,3]
Pol{Float64}: 1.5q²-5.5q+6.0
```

Polynomials  are scalars  for broadcasting.  They can  be sorted (they have
`cmp`   and  `isless`  functions  which   compare  the  valuation  and  the
coefficients), they can be keys in a `Dict` (they have a `hash` function).

The  functions [`divrem`](@ref), `div`, `%`, [`gcd`](@ref), [`gcdx`](@ref),
`lcm`,  [`powermod`](@ref) operate  between true  polynomials over a field,
using   the  polynomial  division.  Over  a   ring  it  is  better  to  use
[`pseudodiv`](@ref)  and  [`srgcd`](@ref)  instead  of [`divrem`](@ref) and
[`gcd`](@ref)   (by  default  [`gcd`](@ref)   between  integer  polynomials
delegates to [`srgcd`](@ref)).

`LinearAlgebra.exactdiv`  does division (over a field or a ring) when it is
exact, otherwise gives an error.

```julia-repl
julia> divrem(q^3+1,2q+1) # changes coefficients to field elements
((1//2)q²+(-1//4)q+1//8, 7//8)

julia> pseudodiv(q^3+1,2q+1) # pseudo-division keeps the ring
(4q²-2q+1, 7)

julia> (4q^2-2q+1)*(2q+1)+7 # but multiplying back gives a multiple of the polynomial
Pol{Int64}: 8q³+8

julia> LinearAlgebra.exactdiv(q+1,2.0) # LinearAlgebra.exactdiv(q+1,Pol(2)) would give an error
Pol{Float64}: 0.5q+0.5

julia> LinearAlgebra.exactdiv(q^2-1,q+1)
Pol{Int64}: q-1
```

```julia-rep1
julia> LinearAlgebra.exactdiv(q-1,q+1)
ERROR: Pol([1, 1]) does not exactly divide Pol([-1, 1])
Stacktrace:
 [1] error(::Pol{Int64}, ::String, ::Pol{Int64})
   @ Base ./error.jl:44
 [2] exactdiv(a::Pol{Int64}, b::Pol{Int64})
   @ LaurentPolynomials ~/.julia/dev/LaurentPolynomials/src/LaurentPolynomials.jl:600
 [3] top-level scope
   @ REPL[14]:1
```
Finally,   `Pol`s  have   methods  `conj`,   `adjoint`  which   operate  on
coefficients,  methods [`positive_part`](@ref), [`negative_part`](@ref) and
[`bar`](@ref)   (useful   for   Kazhdan-Lusztig   theory)   and   a  method
[`randpol`](@ref)  to produce random polynomials. There are also methods to
compute the [`resultant`](@ref) of two polynomials and the
[`discriminant`](@ref) of a polynomial.

Inverting  polynomials is a way to  get a rational fraction `Frac{Pol{T}}`,
where  `Frac`  is  a  general  type  for  fractions. Rational fractions are
normalised  so that the numerator and denominator are true polynomials that
are  prime to each  other. They have  the arithmetic operations  `+`, `-` ,
`*`,  `/`, `//`,  `^`, `inv`,  `one`, `isone`,  `zero`, `iszero` (which can
operate between a `Pol` or a `Number` and a `Frac{Pol{T}}`).

```julia-repl
julia> a=1/(q+1)
Frac{Pol{Int64}}: 1/(q+1)

julia> Pol(2/a) # convert back to `Pol`
Pol{Int64}: 2q+2

julia> numerator(a)
Pol{Int64}: 1

julia> denominator(a)
Pol{Int64}: q+1

julia> m=[q+1 q+2;q-2 q-3]
2×2 Matrix{Pol{Int64}}:
 q+1  q+2
 q-2  q-3

julia> n=inv(Frac.(m)) # convert to rational fractions to invert the matrix
2×2 Matrix{Frac{Pol{Int64}}}:
 (-q+3)/(2q-1)  (q+2)/(2q-1)
 (q-2)/(2q-1)   (-q-1)/(2q-1)

julia> map(x->x(1),n) # evaluate at 1 the inverse matrix
2×2 Matrix{Float64}:
  2.0   3.0
 -1.0  -2.0

julia> map(x->x(1;Rational=true),n) # evaluate at 1 using //
2×2 Matrix{Rational{Int64}}:
  2   3
 -1  -2
```

Rational fractions are also scalars for broadcasting and can be sorted
(have `cmp` and `isless` methods).

Finally, we have nice display in Pluto and IJulia:
```julia-repl
julia> repr(MIME("text/latex"),a)
"\$\\displaystyle{\\frac{1}{q+1}}\$"
```
"""
module LaurentPolynomials
export Pol, @Pol, Frac, bar, coefficients, degree, derivative, discriminant,
 negative_part, positive_part, pseudodiv, randpol, resultant, root, scalar,
 shift, srgcd, valuation

using LinearAlgebra:LinearAlgebra, det_bareiss, exactdiv
using LaTeXStrings
varname::Symbol=:x

struct Pol{T}
  c::Vector{T}
  v::Int
  # Unexported inner constructor that bypasses all checks
  global Pol_(c::AbstractVector{T},v::Integer) where T=new{T}(c,v)
end

"""
`Pol(c::AbstractVector,v::Integer=0;check=true,copy=true)`

Make a polynomial of valuation `v` with coefficients `c`.

Then,  unless `check` is  `false` normalize the  result by making sure that
`c`  has no leading or trailing zeroes (do not set `check=false` unless you
are sure this is already the case).

Unless  `copy=false`  the  contents  of  `c`  are  copied (you can gain one
allocation by setting `copy=false` if you know the contents can be shared)
"""
function Pol(c::AbstractVector{T},v::Integer=0;check=true,copy=true)where T
  if check # normalize c so there are no leading or trailing zeroes
    b=findfirst(!iszero,c)
    if isnothing(b) return Pol_([length(c)>0 ? c[1] : T(0)],0) end
    e=findlast(!iszero,c)
    if b!=1 || e!=length(c) || copy return Pol_(view(c,b:e),v+b-1) end
  end
  Pol_(copy ? Base.copy(c) : c,v)
end

Pol()=Pol_([1],1)
Pol(a::T) where T<:Number=Pol_([a],0)

"""
`Pol(t::Symbol)`

Sets  the name of the variable for  printing `Pol`s to `t`, and returns the
polynomial `Pol([1],1)`.
"""
function Pol(t::Symbol)
  LaurentPolynomials.varname=t
  Pol()
end

"""
`@Pol q`

is equivalent to `q=Pol(:q)` except that it creates `q` in the global scope
of the current module, since it uses `eval`.
"""
macro Pol(t)
  if !(t isa Symbol) error("usage: @Pol <variable name>") end
  Base.eval(Main,:($t=Pol($(Core.QuoteNode(t)))))
end

Base.broadcastable(p::Pol)=Ref(p)

Base.copy(p::Pol)=Pol_(copy(p.c),p.v)

degree(::Number)=0 # convenient
degree(p::Pol)=length(p.c)-1+p.v
valuation(p::Pol)=p.v
coefficients(p::Pol)=p.c
Base.lastindex(p::Pol)=degree(p)
Base.firstindex(p::Pol)=valuation(p)
@inbounds Base.getindex(p::Pol{T},i::Integer) where T=
  i in firstindex(p):lastindex(p) ? p.c[i-p.v+1] : zero(p.c[1])

Base.getindex(p::Pol,i::AbstractVector{<:Integer})=getindex.(Ref(p),i)

Base.convert(::Type{Pol{T}},a::Number) where T=Pol_([T(a)],0)

(::Type{Pol{T}})(a) where T=convert(Pol{T},a)
Base.eltype(p::Pol{T}) where T=T

# like convert for vectors does not always make a copy
Base.convert(::Type{Pol{T}},p::Pol{T1}) where {T,T1}=Pol_(Vector{T}(p.c),p.v)

Base.promote_rule(::Type{Pol{T1}},::Type{Pol{T2}})where {T1,T2}=
  Pol{promote_type(T1,T2)}

Base.promote_rule(::Type{Pol{T1}},::Type{T2})where {T1,T2<:Number}=
  Pol{promote_type(T1,T2)}

Base.isinteger(p::Pol)=isinteger(scalar(p))

function scalar(p::Pol{T})where T
  if iszero(valuation(p)) && iszero(degree(p)) p[0] end
end

function Base.convert(::Type{T},p::Pol) where T<:Number
  res=scalar(p)
  if res===nothing throw(InexactError(:convert,T,p)) end
  convert(T,res)
end

(::Type{T})(p::Pol) where T<:Number=convert(T,p)

Base.cmp(a::Pol,b::Pol)=cmp((!iszero(a),a.v,a.c),(!iszero(b),b.v,b.c))
Base.isless(a::Pol,b::Pol)=cmp(a,b)==-1
Base.hash(a::Pol, h::UInt)=degree(a)==valuation(a)==0 ? hash(a[0],h) : 
  hash(a.v,hash(a.c,h))
#@test Dict(Pol([1,2])=>:a)[Pol([1,2])]==:a

# *one(x) is the diff with Base._evalpoly which makes it work with matrices
function _evalpoly(x, p)
    N = length(p)
    ex = p[end]*one(x) 
    for i in N-1:-1:1
      ex = muladd(x, ex, p[i]*one(x))
    end
    ex
end

(p::Pol{T})(x) where T=_evalpoly(x,p.c)*x^p.v

"""
`shift(p::Pol,s)`
is an efficient way to multiply `p` by `Pol()^s`.
"""
shift(p::Pol{T},s::Integer) where T=Pol_(p.c,p.v+s)

"`positive_part(p::Pol)` keep the terms of degree≥0"
positive_part(p::Pol)=degree(p)<0 ? zero(p) :
   p.v>=0 ? copy(p) : Pol(view(p.c,1-p.v:length(p.c)),0)

"`negative_part(p::Pol)` keep the terms of degree≤0"
negative_part(p::Pol)=degree(p)<=0 ? copy(p) :
  p.v>0 ? zero(p) : Pol(view(p.c,1:1-p.v),p.v)

"`bar(p::Pol)` transform p(q) into p(q⁻¹)"
bar(p::Pol)=Pol_(reverse(p.c),-degree(p))

Base.:(==)(a::Pol, b::Pol)= a.c==b.c && a.v==b.v
Base.:(==)(a::Pol{T},b::Union{Number,T}) where T=b!==nothing && scalar(a)==b
Base.:(==)(b::Union{Number,T},a::Pol{T}) where T=b!==nothing && scalar(a)==b

Base.one(a::Pol)=Pol_([one(a.c[1])],0)
Base.one(::Type{Pol{T}}) where T=Pol_([one(T)],0) # try to avoid this
Base.isone(a::Pol)=scalar(a)==1
Base.zero(::Type{Pol{T}}) where T=Pol_([T(0)],0) # try to avoid this
Base.zero(a::Pol)=Pol_([zero(a.c[1])],0)
Base.iszero(a::Pol)=length(a.c)==1 && iszero(a.c[1])
# next 4 stuff to make transpose and inv using LU work (abs is stupid)
Base.conj(p::Pol{T}) where T=Pol_(conj.(p.c),p.v)
Base.abs(p::Pol)=p
Base.adjoint(a::Pol)=conj(a)
Base.transpose(a::Pol)=a
Base.isfinite(::Pol)=true

ismonomial(p::Pol)=length(p.c)==1

function Base.show(io::IO, ::MIME"text/latex", a::Pol)
  print(io,latexstring(repr(a,context=IOContext(io,:TeX=>true))))
end

function Base.show(io::IO, ::MIME"text/plain", a::Pol)
  if !haskey(io,:typeinfo)
    print(io,typeof(a),": ")
    io=IOContext(io,:typeinfo=>typeof(a))
  end
  show(io,a)
end

# 3 next methods copied from Format.jl in order to have a self-contained file.

# determines when coefficients should be bracketed for unambiguous display
function bracket_if_needed(c::String)
  if match(r"^[-+]?([^-+*/]|√-|{-)*(\(.*\))?$",c)!==nothing c
  else "("*c*")"
  end
end

function format_coefficient(c::String;prod=false)
  if c=="1" ""
  elseif c=="-1" "-"
  else bracket_if_needed(c)*(prod ? "*" : "")
  end
end

const supvec=['⁰','¹','²','³','⁴','⁵','⁶','⁷','⁸','⁹']

function stringexp(io::IO,n::Integer)
  if isone(n) ""
  elseif get(io,:TeX,false)
    n in 0:9 ? "^"*string(n) : "^{"*string(n)*"}"
  elseif get(io,:limit,false)
    res=Char[]
    if n<0 push!(res,'⁻'); n=-n end
    for i in reverse(digits(n)) push!(res,supvec[i+1]) end
    String(res)
  else "^"*string(n)
  end
end

function Base.show(io::IO,p::Pol{T})where T
  if !get(io,:limit,false) && !get(io,:TeX,false) && !get(io,:naive,false)
    if ismonomial(p) && isone(p.c[1]) && p.v==1 && T==Int print(io,"Pol()")
    else print(io,"Pol(",p.c)
      if !iszero(p.v) print(io,",",p.v) end
      print(io,")")
    end
  elseif iszero(p) print(io,"0")
  else
    var=string(get(io,:varname,varname))
    for deg in degree(p):-1:valuation(p)
      c=p[deg]
      if iszero(c) continue end
      c=repr(c; context=IOContext(io,:typeinfo=>typeof(c)))
      if !iszero(deg)
        c=format_coefficient(c,prod=get(io,:prod,false))*var
        if get(io,:naive,false) c*=stringexp(stdout,deg)
        else c*=stringexp(io,deg)
        end
      end
      if c[1]!='-' && deg!=degree(p) c="+"*c end
      print(io,c)
    end
  end
end

function Base.:*(a::Pol{T1},b::Pol{T2})where {T1,T2}
  if iszero(a) || iszero(b) return Pol([a.c[1]*b.c[1]]) end
  # a.c[1] always exists. Not zero(type) since e.g. Mod{T} has no zero method
  res=fill(zero(a.c[1]*b.c[1]),length(a.c)+length(b.c)-1)
  for i in eachindex(a.c), j in eachindex(b.c)
@inbounds res[i+j-1]+=a.c[i]*b.c[j]
  end
  Pol(res,a.v+b.v;copy=false)
end
#@test degree(Pol([[0 1;0 0],[0 0;1 0]])^2)==1

Base.:*(a::Pol, b::Number)=Pol(a.c.*Ref(b),a.v;copy=false)
Base.:*(a::Pol{T}, b::T) where T=Pol(a.c.*Ref(b),a.v;copy=false)
Base.:*(b::Number, a::Pol)=Pol(Ref(b).*a.c,a.v;copy=false)
Base.:*(b::T, a::Pol{T}) where T=Pol(Ref(b).*a.c,a.v;copy=false)
#Base.:*(a::AbstractArray,b::Pol)=a.*b
#Base.:*(a::Pol,b::AbstractArray)=a.*b
Base.:*(::Pol,::Missing)=missing
Base.:*(::Missing,::Pol)=missing

Base.:^(a::Pol, n::Real)=isinteger(n) ? a^Int(n) : root(a,inv(n))

Base.:^(a::Pol, n::Integer)=ismonomial(a) ? Pol_([a.c[1]^n],n*a.v) :
         n>=0 ? Base.power_by_squaring(a,n) :
                Base.power_by_squaring(inv(a),-n)

function Base.:+(a::Pol,b::Pol)
  z=zero(a.c[1]+b.c[1])
  d=b.v-a.v
  if d>=0
    res=fill(z,max(length(a.c),d+length(b.c)))
  @inbounds view(res,eachindex(a.c)).=a.c
  @inbounds view(res,d.+eachindex(b.c)).+=b.c
    Pol(res,a.v;copy=false)
  else
    res=fill(z,max(length(a.c)-d,length(b.c)))
  @inbounds view(res,eachindex(a.c).-d).=a.c
  @inbounds view(res,eachindex(b.c)).+=b.c
    Pol(res,b.v;copy=false)
  end
end

function Base.:-(a::Pol,b::Pol)
  z=zero(a.c[1]+b.c[1])
  d=b.v-a.v
  if d>=0
    res=fill(z,max(length(a.c),d+length(b.c)))
  @inbounds view(res,eachindex(a.c)).=a.c
  @inbounds view(res,d.+eachindex(b.c)).-=b.c
    Pol(res,a.v;copy=false)
  else
    res=fill(z,max(length(a.c)-d,length(b.c)))
  @inbounds view(res,eachindex(a.c).-d).=a.c
  @inbounds view(res,eachindex(b.c)).-=b.c
    Pol(res,b.v;copy=false)
  end
end

Base.:+(a::Pol, b::Number)=a+Pol(b)
Base.:+(b::Number, a::Pol)=Pol(b)+a
Base.:-(a::Pol)=Pol_(-a.c,a.v)
Base.:-(b::Number, a::Pol)=Pol(b)-a
Base.:-(a::Pol,b::Number)=a-Pol(b)
Base.div(a::Pol,b::Number)=Pol(div.(a.c,b),a.v;copy=false)

myexactdiv(a,b)=exactdiv(a,b)
# compared to LinearAlgebra.exactdiv this function gives an error if not exact
function myexactdiv(a::Integer,b::Integer)
  (d,r)=divrem(a,b)
  if !iszero(r) error(b," does not divide ",a,": widen integer type?") end
  d
end

function coeffexactdiv(a::Pol,b)
  if isone(b) return a end
  c=myexactdiv.(a.c,b)
  Pol_(c,a.v)
end
LinearAlgebra.exactdiv(a::Pol,b::Number)=coeffexactdiv(a,b)

Base.:/(p::Pol,q::Number)=Pol_(p.c./Ref(q),p.v)
Base.://(p::Pol,q::Number)=Pol_(p.c.//Ref(q),p.v)
Base.:/(p::Pol{T},q::T) where T=Pol_(p.c./Ref(q),p.v)
Base.://(p::Pol{T},q::T) where T=Pol_(p.c.//Ref(q),p.v)

derivative(a::Pol)=Pol([(i+a.v-1)*v for (i,v) in enumerate(a.c)],a.v-1,copy=false)

"""
`divrem(a::Pol, b::Pol)`

`a`  and `b`  should be  true polynomials  (have a  nonnegative valuation).
Computes  `(q,r)` such that `a=q*b+r` and `degree(r)<degree(b)`. It is type
stable if the coefficients of `b` are in a field.
"""
function Base.divrem(a::Pol, b::Pol)
  if iszero(b) throw(DivideError) end
  if degree(b)>degree(a) return (zero(a),a) end
  if a.v<0 || b.v<0 error("arguments should be true polynomials") end
  a,b=promote(a,b)
  d=bestinv(b.c[end])
  z=zero(a.c[1]+b.c[1]+d)
  r=fill(z,1+degree(a))
  view(r,a.v+1:length(r)).=a.c
  q=fill(z,length(r)-degree(b))
  for i in length(r):-1:degree(b)+1
    if iszero(r[i]) c=zero(d)
    else c=r[i]*d
#     view(r,i-length(b.c)+1:i).-=Ref(c).*b.c
      @inbounds for j in eachindex(b.c)
        r[j+i-length(b.c)]-=c*b.c[j]
      end
    end
    q[i-degree(b)]=c
  end
  Pol(q),Pol(r)
end

function LinearAlgebra.exactdiv(a::Pol,b::Pol)
  if isone(b) || iszero(a) return a end
  if iszero(b) throw(DivideError) end
  d=a.v-b.v
  if !iszero(a.v) a=shift(a,-a.v) end
  if !iszero(b.v) b=shift(b,-b.v) end
  if degree(b)>degree(a) error(b," does not exactly divide ",a) end
  z=zero(a.c[1]+b.c[1])
  r=fill(z,1+degree(a))
  view(r,a.v+1:length(r)).=a.c
  q=fill(z,length(r)-degree(b))
  for i in length(r):-1:degree(b)+1
    c=myexactdiv(r[i],b.c[end])
#   view(r,i-length(b.c)+1:i).-=Ref(c).*b.c
    if !iszero(c)
      @inbounds for j in eachindex(b.c)
        r[j+i-length(b.c)]-=c*b.c[j]
      end
    end
    q[i-length(b.c)+1]=c
  end
  if !iszero(r) error(b," does not exactly divide ",a) end
  Pol(q,d)
end

"""
`pseudodiv(a::Pol, b::Pol)`

pseudo-division  of `a` by `b`.  If `d` is the  leading coefficient of `b`,
computes   `(q,r)`   such   that   `d^(degree(a)+1-degree(b))a=q*b+r`   and
`degree(r)<degree(b)`. Does not do division so works over any ring.
For true polynomials (errors if the valuation of `a` or of `b` is negative).

```julia-repl
julia> pseudodiv(q^2+1,2q+1)
(2q-1, 5)

julia> (2q+1)*(2q-1)+5
Pol{Int64}: 4q²+4
```
See Knuth AOCP2 4.6.1 Algorithm R
"""
function pseudodiv(a::Pol, b::Pol)
  if isone(b) || iszero(a) return a,zero(a) end
  if iszero(b) throw(DivideError) end
  d=b.c[end]
  if degree(a)<degree(b) 
    return (zero(a),d^(max(0,degree(a)+1-degree(b)))*a)
  end
  if a.v<0 || b.v<0 error("arguments should be true polynomials") end
  z=zero(a.c[1]+b.c[1])
  r=fill(z,1+degree(a))
  view(r,a.v+1:length(r)).=a.c
  q=fill(z,length(r)-degree(b))
  for i in length(r):-1:degree(b)+1
    c=r[i]
    if !isone(d) # avoids two allocs for monic divisors
      r.*=Ref(d)
      q.*=Ref(d)
    end
    if !iszero(c)
      for j in eachindex(b.c) r[j+i-length(b.c)]-=c*b.c[j] end
    end
    q[i-degree(b)]=c
  end
  Pol(q),Pol(r)
end
#@test  pseudodiv(Pol(3),Pol([1,0,2]))==(Pol(0),Pol(3))

"""
`srgcd(a::Pol,b::Pol)`

sub-resultant gcd: gcd of polynomials over a unique factorization domain
```julia-repl
julia> srgcd(4q+4,6q^2-6)
Pol{Int64}: 2q+2
```
See Knuth AOCP2 4.6.1 Algorithm C
"""
function srgcd(a::Pol,b::Pol)
  if iszero(b) return a end
  if iszero(a) return b end
  v=min(valuation(a),valuation(b))
  a=shift(a,-valuation(a));b=shift(b,-valuation(b)) # reducing degree cheap
  if degree(b)>degree(a) return shift(srgcd(b,a),v) end
  ca=gcd(a.c);a=coeffexactdiv(a,ca)
  cb=gcd(b.c);b=coeffexactdiv(b,cb)
  d=gcd(ca,cb)
  g=one(a.c[1])
  h=one(a.c[1])
  while true
    δ=degree(a)-degree(b)
    _,r=pseudodiv(a,b)
    if iszero(r)
      cb=gcd(b.c);b=coeffexactdiv(b,cb)
      return isone(d) ? shift(b,v) : Pol_(b.c.*Ref(d),b.v+v)
    elseif degree(r)==0
      return Pol_([d],v)
    end
    a=b
    gh=g*h^δ
    b=coeffexactdiv(r,gh)
    g=a[end]
    if δ>1
      h=myexactdiv(g^δ,h^(δ-1))
    else
      h=g^δ*h^(1-δ)
    end
  end
end

Base.gcd(p::Pol{<:Integer},q::Pol{<:Integer})=srgcd(p,q)
Base.gcd(v::AbstractArray{<:Pol})=reduce(gcd,v)
Base.lcm(p::Pol,q::Pol)=exactdiv(p*q,gcd(p,q))
Base.lcm(m::AbstractArray{<:Pol})=reduce(lcm,m)

Base.div(a::Pol, b::Pol)=divrem(a,b)[1]
Base.:%(a::Pol, b::Pol)=divrem(a,b)[2]
Base.:%(a::Pol{<:Integer}, b::Pol{<:Integer})=divrem(a,b)[2]

"""
`gcd(p::Pol,  q::Pol)` computes the  `gcd` of the  polynomials. It uses the
subresultant algorithms for the `gcd` of integer polynomials.

```julia-repl
julia> gcd(2q+2,2q^2-2)
Pol{Int64}: 2q+2

julia> gcd((2q+2)//1,(2q^2-2)//1)
Pol{Rational{Int64}}: q+1
```
"""
function Base.gcd(p::Pol,q::Pol)
  if degree(q)>degree(p)
    p,q=q,p
  end
  p,q=promote(p,q)
  while !iszero(q)
    q=q/q.c[end]
    (q,p)=(divrem(p,q)[2],q)
  end
  Pol(p.c.*Ref(inv(p.c[end])),p.v;copy=false)
end

"""
  `gcdx(a::Pol,b::Pol)`

for  polynomials  over  a  field  returns `d,u,v`  such  that `d=ua+vb` and
`d=gcd(a,b)`.

```julia-repl
julia> gcdx(q^3-1//1,q^2-1//1)
(q-1, 1, -q)
```
"""
function Base.gcdx(a::Pol, b::Pol)
  a,b=promote(a, b)
  # a0, b0=a, b
  s0, s1=one(a), zero(a)
  t0, t1=s1, s0
  # The loop invariant is: s0*a0 + t0*b0 == a
  x,y=a,b
  while y != 0
    q,q1=divrem(x, y)
    x, y=y, q1
    s0, s1=s1, s0 - q*s1
    t0, t1=t1, t0 - q*t1
  end
  (x, s0, t0)./Ref(x[end])
end
#@test gcdx(Pol([-3,-2,1,3]), Pol([-1,4,-1]))==(Pol([1]), Pol([-172//543, 47//543]), Pol([-9//181, 95//543, 47//181]))

"""
`powermod(p::Pol, x::Integer, q::Pol)` computes ``p^x \\pmod m``.
```julia-repl
julia> powermod(q-1//1,3,q^2+q+1)
Pol{Rational{Int64}}: 6q+3
```
"""
function Base.powermod(p::Pol, x::Integer, q::Pol)
  x==0 && return one(q)
  b=p%q
  t=prevpow(2, x)
  r=one(p)
  while true
    if x>=t
     r=(r*b)%q
      x-=t
    end
    t >>>= 1
    t<=0 && break
    r=(r*r)%q
  end
  r
end

"""
`randpol(T,d)`

polynomial of degree `d` with random coefficients from `T`
```julia-rep1
julia> randpol(-1:1,7)
Pol{Int64}: -q⁷+q⁶-q⁵-q⁴+q²+1
```
"""
randpol(T,d::Integer)=Pol(rand(T,d+1))

"""
`Pol(x::AbstractVector,y::AbstractVector)`

Interpolation:  find a `Pol` (of  nonnegative valuation) of smallest degree
taking  values `y` at points  `x`. The values `y`  should be in a field for
the function to be type stable.

```julia-repl
julia> p=Pol([1,1,1])
Pol{Int64}: q²+q+1

julia> vals=p.(1:5)
5-element Vector{Int64}:
  3
  7
 13
 21
 31

julia> Pol(1:5,vals*1//1)
Pol{Rational{Int64}}: q²+q+1

julia> Pol(1:5,vals*1.0)
Pol{Float64}: 1.0q²+1.0q+1.0
```
"""
function Pol(pts::AbstractVector,vals::AbstractVector)
  if length(pts)!=length(vals)
    error("interpolation points and values must have same length")
  end
  vals=collect(vals)
  a=map(eachindex(pts))do i
    for k in i-1:-1:1
      if pts[i]==pts[k] error("interpolating points must be distinct") end
      vals[k]=(vals[k+1]-vals[k])/(pts[i]-pts[k])
    end
    vals[1]
  end
  p=Pol_([a[end]],0)
  for i in length(pts)-1:-1:1
    p=p*Pol_([-pts[i],1],0)+a[i]
  end
  p
end

Base.denominator(p::Pol)=lcm(denominator.(p.c))
Base.numerator(p::Pol{<:Rational{T}}) where T=convert(Pol{T},p*denominator(p))
Base.numerator(p::Pol{<:Integer})=p

function root(x::Pol,n::Union{Integer,Rational{<:Integer}}=2)
  n=Int(n)
  if !ismonomial(x) || !iszero(x.v%n) error("root($x,$n) not implemented") end
  c=x.c[1]
  Pol_([isone(c) ? c : root(c,n)],div(x.v,n))
end
#@test root(4Pol()^2)==Pol([2],1)

root(x::AbstractFloat,n=2)=x^(1/n)

function root(a::Integer,n=2)
  if n!=2 error("root($a,$n) not implemented") end
  r=isqrt(a)
  if r^2==a return r end
  error("root($a,$n) not implemented")
end

"""
`resultant(p::Pol,q::Pol)`

The  function  computes  the  resultant  of  the  two  polynomials,  as the
determinant of the Sylvester matrix.
```julia-repl
julia> resultant(q^3+q+1,derivative(q^3+q+1))
31
```
"""
function resultant(p::Pol,q::Pol)
  if iszero(p) || iszero(q) return zero(p) end
  l=max(0,degree(p)+degree(q))
  if degree(p)==degree(q)==0 return one(p[end]) end
  m=fill(zero(p[end]),l,l)
  for i in 1:degree(q) m[i,i:i+degree(p)]=p[end:-1:0] end
  for i in 1:degree(p) m[i+degree(q),i:i+degree(q)]=q[end:-1:0] end
  det_bareiss(m)
end

"""
`discriminant(p::Pol)`

is up to a factor the resultant of the polynomial with its derivative. This
detects multiple zeroes.
```julia-repl
julia> discriminant(q^3+q+1)
-31
```
"""
discriminant(p::Pol)=(-1)^binomial(degree(p),2)*resultant(p,derivative(p))*
  1//p[end]

discriminant(p::Pol{<:Integer})=myexactdiv((-1)^binomial(degree(p),2)*resultant(p,derivative(p)),p[end])
#@test discriminant(Pol([1,0,1]))==-4

#---------------------- Frac-------------------------------------
## cannot use Rational{T} since it forces T<:Integer
struct Frac{T}
  num::T
  den::T
  # Unexported inner constructor that bypasses all checks
  global Frac_(num::T,den::T) where T=new{T}(num,den)
end

Base.numerator(a::Frac)=a.num
Base.denominator(a::Frac)=a.den
Base.isfinite(::Frac)=true

root(f::Frac,n=2)=root(numerator(f),n)//root(denominator(f),n)

function Base.convert(::Type{Frac{T}},p::Frac{T1}) where {T,T1}
  Frac_(convert(T,p.num),convert(T,p.den))
end

(::Type{Frac{T}})(a::Frac) where {T}=convert(Frac{T},a)
(::Type{Pol{T}})(a::Frac) where {T}=convert(Pol{T},a)
(::Type{Frac{T}})(a::Number) where T=convert(Frac{T},a)

Base.broadcastable(p::Frac)=Ref(p)
Base.:*(a::AbstractArray,b::Frac)=a.*b
Base.:*(a::Frac,b::AbstractArray)=a.*b
Base.:*(::Frac,::Missing)=missing
Base.:*(::Missing,::Frac)=missing

Base.copy(a::Frac)=Frac_(a.num,a.den)
Base.one(a::Frac)=Frac_(one(a.num),one(a.den))
Base.one(::Type{Frac{T}}) where T =Frac_(one(T),one(T)) # avoid this
Base.isone(a::Frac)=a.num==a.den
Base.zero(::Type{Frac{T}}) where T =Frac_(zero(T),one(T)) # avoid this
Base.zero(a::Frac)=Frac_(zero(a.num),one(a.num))
Base.iszero(a::Frac)=iszero(a.num)
# next 4 methods are to make inv using LU work (abs is stupid)
Base.abs(p::Frac)=p
Base.conj(p::Frac)=Frac_(conj(p.num),conj(p.den))
Base.adjoint(a::Frac)=conj(a)
Base.transpose(a::Frac)=a
Base.:(==)(a::Frac{<:Pol{<:Integer}},b::Frac{<:Pol{<:Integer}})=a.num==b.num && a.den==b.den
Base.:(==)(a::Frac{<:Pol{<:Rational{<:Integer}}},b::Frac{<:Pol{<:Rational{<:Integer}}})=a.num==b.num && a.den==b.den
function Base.:(==)(a::Frac{<:Pol},b::Frac{<:Pol})
  a1=a.num;a2=a.den;b1=b.num;b2=b.den
  if !isone(a2[end]) a1*=1//a2[end];a2*=1//a2[end] end
  if !isone(b2[end]) b1*=1//b2[end];b2*=1//b2[end] end
  a1==b1 && a2==b2
end
Base.:(==)(a::Frac,b::Frac)=iszero(a-b)
function Base.:(==)(a::Frac,b)
  if applicable(numerator,b) && applicable(denominator,b)
    a.num==numerator(b) && a.den==denominator(b)
  else false end
end
Base.cmp(a::Frac,b::Frac)=cmp((a.num,a.den),(b.num,b.den))
function Base.hash(a::Frac, h::UInt) # valid only for Frac{<:Pol}
  a1=a.num;a2=a.den
  if !isone(a2[end]) a1*=1//a2[end];a2*=1//a2[end] end
  hash(a1,hash(a2,h))
end
Base.isless(a::Frac,b::Frac)=cmp(a,b)==-1

function Base.show(io::IO, ::MIME"text/latex", a::Frac)
  print(io,latexstring(repr(a,context=IOContext(io,:TeX=>true))))
end

function Base.show(io::IO, ::MIME"text/plain", a::Frac)
  if !haskey(io,:typeinfo)
    print(io,typeof(a),": ")
    io=IOContext(io,:typeinfo=>typeof(a))
  end
  show(io,a)
end

function Base.show(io::IO,a::Frac)
  if !get(io, :limit, false) && !get(io, :TeX, false)
    print(io,"Frac(",a.num,",",a.den,")")
    return
  end
  if haskey(io,:typeinfo) && isone(a.den)
    print(io,a.num)
    return
  end
  if get(io,:TeX,false)
    print(io,"\\displaystyle{\\frac{",a.num,"}{",a.den,"}}")
  else
    n=sprint(show,a.num; context=io)
    print(io,bracket_if_needed(n))
    n=sprint(show,a.den; context=io)
    print(io,"/",bracket_if_needed(n))
 end
end

Base.inv(a::Frac)=Frac_(a.den,a.num)

Base.:^(a::Frac, n::Integer)= n>=0 ? Base.power_by_squaring(a,n) :
                              Base.power_by_squaring(inv(a),-n)
Base.:+(a::Frac,b::Frac)=Frac(a.num*b.den+a.den*b.num,a.den*b.den)
Base.:+(a::Frac{<:T},b::Union{Number,T}) where T=+(promote(a,b)...)
Base.:+(b::Union{Number,T},a::Frac{<:T}) where T=+(promote(a,b)...)
Base.:-(a::Frac)=Frac_(-a.num,a.den)
Base.:-(a::Frac,b::Frac)=Frac(a.num*b.den-a.den*b.num,a.den*b.den)
Base.:-(a::Frac{<:T},b::Union{Number,T}) where T=-(promote(a,b)...)
Base.:-(b::Union{Number,T},a::Frac{<:T}) where T=-(promote(b,a)...)
Base.:*(a::Frac,b::Frac)=Frac(a.num*b.num,a.den*b.den)
Base.:*(a::Frac{<:Pol},b::Pol)=Frac(a.num*b,a.den)
Base.:*(b::Pol,a::Frac{<:Pol})=Frac(a.num*b,a.den)
Base.:*(a::Frac{<:Pol},b::Number)=Frac(a.num*b,a.den)
Base.:*(b::Number,a::Frac{<:Pol})=a*b

#----------------------------------------------------------------------

# make both non-Laurent pols, one of valuation 0
function make_positive(a::Pol,b::Pol)
  if iszero(a) return (a,one(b)) end
  v=a.v-b.v
  shift(a,max(v,0)-a.v),shift(b,-min(v,0)-b.v)
end

Frac(a::Pol,b::Pol;prime=false)=Frac(promote(a,b)...;prime)

"""
`Frac(a::Pol,b::Pol;prime=false)`

Makes  the  rational  fraction  with  numerator  `a`  and  denominator `b`.
Polynomials  `a` and  `b` are  promoted to  the same  coefficient type, and
checked  for being true polynomials (otherwise  they are both multiplied by
the  same power  of `Pol()`  so they  become true  polynomials), and unless
`prime=true` they are both divided by a non-trivial common `gcd`.
```julia-repl
julia> Frac(q^2+q,q^3-q)
Frac{Pol{Int64}}: 1/(q-1)
```
Rational   fractions  of  `Pol{<:Integer}`  are   normalized  so  that  the
coefficients  of  `a`  and  `b`  have  no  common  divisor  and the leading
coefficient of `b` is positive.

Rational  fractions  of  `Pol{<:Rational}`  are  normalized  so that `b` is
monic.
"""
function Frac(a::Pol{T},b::Pol{T};prime=false)::Frac{Pol{T}} where T
  if iszero(b) error("division by 0") end
  a,b=make_positive(a,b)
  if !prime
    d=gcd(a,b)
    a,b=exactdiv(a,d),exactdiv(b,d)
  end
  if T<:Integer && b[end]<0
    a,b=(-a,-b)
  elseif T<:Rational && b[end]!=1
    a,b=(a//b[end],b//b[end])
  end
  Frac_(a,b)
end

function Pol(p::Frac{<:Pol})
  if ismonomial(p.den)
    if isone(p.den.c[1]^2) return Pol(p.num.c.*Ref(p.den.c[1]),p.num.v-p.den.v)
    else return Pol(p.num.c.//Ref(p.den.c[1]),p.num.v-p.den.v)
    end
  end
  error("cannot convert ",p," to Pol")
end

Base.convert(::Type{Pol{T}},p::Frac) where {T}=convert(Pol{T},Pol(p))

function Base.convert(::Type{Frac{T}},p::Pol) where T
  f=Frac(convert(T,p),convert(T,one(p));prime=true)
  Frac_(convert(T,f.num),convert(T,f.den))
end

function Base.convert(::Type{Frac{Pol{T}}},a::Frac{<:Pol{<:Rational{T}}}) where T<:Integer
  n=numerator(a)
  d=denominator(a)
  Frac(numerator(n)*denominator(d),numerator(d)*denominator(n))
end

function Base.convert(::Type{Frac{Pol{T}}},p::Pol{Rational{T1}}) where{T,T1}
  T2=Pol{promote_type(T,T1)}
  Frac_(convert(T2,numerator(p)),convert(T2,denominator(p)))
end

Base.convert(::Type{Frac{T}},p::Number) where {T<:Pol}=
  Frac_(convert(T,p),convert(T,1))

Base.promote_rule(::Type{Pol{T1}},::Type{Frac{Pol{T2}}})where {T1,T2}=
  Frac{Pol{promote_type(T1,T2)}}

Base.promote_rule(::Type{Pol{Rational{T1}}},::Type{Frac{Pol{T2}}})where {T1,T2}=
  Frac{Pol{promote_type(T1,T2)}}

Base.promote_rule(::Type{T1},::Type{Frac{T2}})where {T1<:Number,T2<:Pol}=
  Frac{promote_type(T1,T2)}

Base.promote_rule(::Type{Frac{T1}},::Type{Frac{T2}})where {T1<:Pol,T2<:Pol}=
  Frac{promote_type(T1,T2)}

#@test (q+1)/(q-1)+q//1==(q^2+1)//(q-1)
#@test q//1+(q+1)/(q-1)==(q^2+1)//(q-1)
#@test 2/(2q+2)==1/(q+1)
#@test inv(-q-1)==-1/(q+1)
#@test 2*(1/(2q+2))==1/(q+1)

function Frac(a::Pol)
  if a.v>0 return Frac_(a,one(a)) end
  Frac(a,one(a);prime=true)
end

bestinv(x)=isone(x) ? x : isone(-x) ? x : inv(x*1//1)

function Base.inv(p::Pol)
  if iszero(p) error("division by 0") end
  if ismonomial(p) return Pol_([bestinv(p.c[1])],-p.v) end
  Frac(make_positive(one(p),p)...)
end

function Base.:/(a::Pol,b::Pol)
  if iszero(b) error("division by 0") end
  if ismonomial(b) return Pol_(a.c*bestinv(b.c[1]),a.v-b.v) end
  Frac(a,b)
end
Base.:/(a::Frac,b::Frac)=a//b
Base.:/(p::Number,q::Pol)=p*inv(q)
Base.:/(a::Union{Number,Pol},b::Frac{<:Pol})=a//b
Base.:/(a::Frac{<:Pol},b::Union{Number,Pol})=a//b

Base.://(a::Frac{<:Pol},b::Pol)=Frac(a.num,a.den*b)
Base.://(a::Frac{<:Pol},b::Number)=Frac(a.num,a.den*b;prime=true)
Base.://(a::Union{Number,Pol},b::Frac{<:Pol})=a*inv(b)
Base.://(p::Number,q::Pol)=Frac(Pol(p),q;prime=true)
Base.://(a::Frac,b::Frac)=Frac(a.num*b.den,a.den*b.num)

function Base.://(a::Pol,b::Pol)
  if iszero(b) error("division by 0") end
  if ismonomial(b) return Pol(a.c.//Ref(b.c[1]),a.v-b.v) end
  Frac(a,b)
end

function (p::Frac{<:Pol})(x;Rational=false)
  d=p.den(x)
  if iszero(d) error("division by 0") end
  Rational ? p.num(x)//d : p.num(x)/d
end
# @btime inv(Frac.([q+1 q+2;q-2 q-3])) setup=(q=Pol())
# 1.9.3   27.855 μs (673 allocations: 46.39 KiB)
# 1.10.13 19.299 μs (464 allocations: 30.78 KiB)
# 1.11.7  17.459 μs (813 allocations: 28.84 KiB)
# 1.12.6  12.960 μs (790 allocations: 27.81 KiB)
# 1.13.3  12.011 μs (794 allocations: 27.92 KiB)
end
