### Custom CRN Function Implementations ###
"""
    mm(X,v,K) = v*X / (X + K)

A Michaelis-Menten rate function.
"""
mm(X, v, K) = v * X / (X + K)
@register_symbolic mm(X, v, K)
@register_derivative mm(X, v, K) 1 (v * K) / (X + K)^2
@register_derivative mm(X, v, K) 2 X / (X + K)
@register_derivative mm(X, v, K) 3 -v * X / (X + K)^2

# Registers the repressing Michaelis-Menten function.
"""
    mmr(X,v,K) = v*K / (X + K)

A repressive Michaelis-Menten rate function.
"""
mmr(X, v, K) = v * K / (X + K)
@register_symbolic mmr(X, v, K)
@register_derivative mmr(X, v, K) 1 -(v * K) / (X + K)^2
@register_derivative mmr(X, v, K) 2 K / (X + K)
@register_derivative mmr(X, v, K) 3 v * X / (X + K)^2

# Divide by the largest power before evaluating it. For 0 < n < 1 the
# individual powers are safe, but the ratio of the bases can underflow.
_hill_power(x, scale, n) = n < 1 ? x^n / scale^n : (x / scale)^n

# A large v can bring an underflowed ratio back into range. Split the
# power so that v is multiplied in before the second half of the power.
function _hill_numerator(v, r, x, scale, n)
    if r isa AbstractFloat && r < floatmin(typeof(r)) && x > 0
        # The amplitude may have a wider range than the concentrations.
        T = v isa AbstractFloat ? promote_type(typeof(v), typeof(r)) : typeof(r)
        half = _hill_power(T(x), T(scale), T(n) / 2)
        return (v * half) * half
    end
    return v * r
end

function _hill(X, v, K, n)
    if X isa Real && K isa Real && n isa Real && X >= 0 && K >= 0 && n > 0
        if X < K
            r = _hill_power(X, K, n)
            return _hill_numerator(v, r, X, K, n) / (1 + r)
        elseif X > 0
            return v / (1 + _hill_power(K, X, n))
        end
    end
    return v * X^n / (X^n + K^n)
end

"""
    hill(X,v,K,n) = v*(X^n) / (X^n + K^n)

A Hill rate function.
"""
hill(X, v, K, n) = _hill(X, v, K, n)
@register_symbolic hill(X, v, K, n)

"""
    hillr(X,v,K,n) = v*(K^n) / (X^n + K^n)

A repressive Hill rate function.
"""
hillr(X, v, K, n) = _hill(K, v, X, n)
@register_symbolic hillr(X, v, K, n)

"""
    hillar(X,Y,v,K,n) = v*(X^n) / (X^n + Y^n + K^n)

An activation/repressing Hill rate function.
"""
function hillar(X, Y, v, K, n)
    if X isa Real && Y isa Real && K isa Real && n isa Real &&
            X >= 0 && Y >= 0 && K >= 0 && n > 0
        scale = max(X, Y, K)
        if scale > 0
            x = _hill_power(X, scale, n)
            y = _hill_power(Y, scale, n)
            k = _hill_power(K, scale, n)
            return _hill_numerator(v, x, X, scale, n) / (x + y + k)
        end
    end
    return v * X^n / (X^n + Y^n + K^n)
end
@register_symbolic hillar(X, Y, v, K, n)

# Scale X^(n - 1) directly. Computing X^n first can lose a representable
# slope, while forming 1 / X can overflow for very small concentrations.
function _hill_factor(X, n, others...)
    scale = max(abs(X), abs.(others)...)
    # Keep the ratio intact when Symbolics simplifies a literal n = 2.
    # Otherwise (X / scale) / scale becomes X / scale^2.
    x = ifelse(X == scale, 1, X / scale)
    denom = x^n + sum(z -> (z / scale)^n, others)
    # For a fractional exponent the ratio itself can underflow before
    # taking a negative power. Keep the two powers separate in that case.
    slope = ifelse(n < 1, X^(n - 1) / scale^n, x^(n - 1) / scale)
    return n * slope / denom
end

_hill_dx(X, v, K, n) = hillr(X, v, K, n) * _hill_factor(X, n, K)

# Every logarithm in the exponent derivative is weighted by the corresponding
# power. For n > 0, the limit of X^n * log(X) at zero is zero.
_hill_log(X) = log(ifelse(X == 0, 1, X))
_hill_dn(X, v, K, n) = hill(X, v, K, n) * hillr(X, 1, K, n) * (_hill_log(X) - _hill_log(K))

@register_derivative hill(X, v, K, n) 1 _hill_dx(X, v, K, n)
@register_derivative hill(X, v, K, n) 2 hill(X, 1, K, n)
@register_derivative hill(X, v, K, n) 3 -_hill_dx(K, v, X, n)
@register_derivative hill(X, v, K, n) 4 _hill_dn(X, v, K, n)

@register_derivative hillr(X, v, K, n) 1 -_hill_dx(X, v, K, n)
@register_derivative hillr(X, v, K, n) 2 hillr(X, 1, K, n)
@register_derivative hillr(X, v, K, n) 3 _hill_dx(K, v, X, n)
@register_derivative hillr(X, v, K, n) 4 -_hill_dn(X, v, K, n)

@register_derivative hillar(X, Y, v, K, n) 1 _hill_factor(X, n, Y, K) *
    (hillar(Y, X, v, K, n) + hillar(K, Y, v, X, n))
@register_derivative hillar(X, Y, v, K, n) 2 -hillar(X, Y, v, K, n) * _hill_factor(Y, n, X, K)
@register_derivative hillar(X, Y, v, K, n) 3 hillar(X, Y, 1, K, n)
@register_derivative hillar(X, Y, v, K, n) 4 -hillar(X, Y, v, K, n) * _hill_factor(K, n, Y, X)
@register_derivative hillar(X, Y, v, K, n) 5 hillar(X, Y, v, K, n) *
    (hillar(Y, X, 1, K, n) * (_hill_log(X) - _hill_log(Y)) +
     hillar(K, Y, 1, X, n) * (_hill_log(X) - _hill_log(K)))

# Tuple storing all registered function (for use in various functionalities).
const registered_funcs = (mm, mmr, hill, hillr, hillar)

# Numerical problems keep the stable Hill calls by default. Explicit expansion
# and symbolic model constructors still produce the original algebraic expressions.
function expand_rate_functions(rate, expand)
    if isnothing(expand)
        is_mm(expr) = iscall(expr) && operation(expr) in (mm, mmr)
        hasnode(is_mm, rate) || return rate
        return replacenode(rate, expr -> is_mm(expr) ? expand_catalyst_function(expr) : expr)
    end
    return expand ? expand_registered_functions(rate) : rate
end

### Custom CRN FUnction-related Functions ###

"""
expand_registered_functions(in)

Takes an expression, and expands registered function expressions. E.g. `mm(X,v,K)` is replaced
with v*X/(X+K). Currently supported functions: `mm`, `mmr`, `hill`, `hillr`, and `hillar`. Can
be applied to a reaction system, a reaction, an equation, or a symbolic expression. The input
is not modified, while an output with any functions expanded is returned. If applied to a
reaction system model, the returned system has its own, empty cache of network properties (the
input's cached network properties are not changed).
"""
function expand_registered_functions(expr)
    if hasnode(is_catalyst_function, expr)
        expr = replacenode(expr, expand_catalyst_function)
    end
    return expr
end

# Checks whether an expression corresponds to a catalyst function call (e.g. `mm(X,v,K)`).
function is_catalyst_function(expr)
    iscall(expr) || (return false)
    return operation(expr) in registered_funcs
end

# If the input expression corresponds to a catalyst function call (e.g. `mm(X,v,K)`), returns
# it in its expanded form. If not, returns the input expression.
function expand_catalyst_function(expr)
    is_catalyst_function(expr) || (return expr)
    args = sorted_arguments(expr)
    if operation(expr) == Catalyst.mm
        return args[2] * args[1] / (args[1] + args[3])
    elseif operation(expr) == Catalyst.mmr
        return args[2] * args[3] / (args[1] + args[3])
    elseif operation(expr) == Catalyst.hill
        return args[2] * (args[1]^args[4]) / ((args[1])^args[4] + (args[3])^args[4])
    elseif operation(expr) == Catalyst.hillr
        return args[2] * (args[3]^args[4]) / ((args[1])^args[4] + (args[3])^args[4])
    elseif operation(expr) == Catalyst.hillar
        return args[3] * (args[1]^args[5]) /
               ((args[1])^args[5] + (args[2])^args[5] + (args[4])^args[5])
    end
end

# If applied to a Reaction, return a reaction with its rate modified.
function expand_registered_functions(rx::Reaction)
    Reaction(expand_registered_functions(rx.rate), rx.substrates, rx.products,
        rx.substoich, rx.prodstoich, rx.netstoich, rx.only_use_rate, rx.metadata)
end

# If applied to a Equation, returns it with it applied to lhs and rhs.
function expand_registered_functions(eq::Equation)
    return expand_registered_functions(eq.lhs) ~ expand_registered_functions(eq.rhs)
end

# If applied to a continuous event, returns it applied to conditions, affect, and affect_neg.
function expand_registered_functions(ce::MT.SymbolicContinuousCallback)
    conditions = expand_registered_functions(ce.conditions)
    affect_eqs = isnothing(ce.affect) ? nothing : expand_registered_functions(ce.affect.affect)
    affect_neg_eqs = isnothing(ce.affect_neg) ? nothing : expand_registered_functions(ce.affect_neg.affect)
    disc_ps = isnothing(ce.affect) ? MT.SymbolicT[] : ce.affect.discrete_parameters
    return MT.SymbolicContinuousCallback(conditions, affect_eqs;
        affect_neg = affect_neg_eqs, discrete_parameters = disc_ps)
end

# If applied to a discrete event, returns it applied to condition and affect.
function expand_registered_functions(de::MT.SymbolicDiscreteCallback)
    conditions = expand_registered_functions(de.conditions)
    affect_eqs = isnothing(de.affect) ? nothing : expand_registered_functions(de.affect.affect)
    disc_ps = isnothing(de.affect) ? MT.SymbolicT[] : de.affect.discrete_parameters
    return MT.SymbolicDiscreteCallback(conditions, affect_eqs; discrete_parameters = disc_ps)
end

# If applied to a vector, applies it to every element in the vector.
function expand_registered_functions(vec::Vector)
    return [Catalyst.expand_registered_functions(element) for element in vec]
end

# If applied to a ReactionSystem, applied function to all Reactions and other Equations, and return updated system.
# Currently, `ModelingToolkitBase.has_X_events` returns `true` even if event vector is empty (hence
# this function cannot be used).
function expand_registered_functions(rs::ReactionSystem)
    @set! rs.eqs = Catalyst.expand_registered_functions(get_eqs(rs))
    @set! rs.rxs = Catalyst.expand_registered_functions(get_rxs(rs))
    if !isempty(MT.get_continuous_events(rs))
        @set! rs.continuous_events = Catalyst.expand_registered_functions(MT.get_continuous_events(rs))
    end
    if !isempty(MT.get_discrete_events(rs))
        @set! rs.discrete_events = Catalyst.expand_registered_functions(MT.get_discrete_events(rs))
    end
    return with_new_networkproperties(rs)
end
