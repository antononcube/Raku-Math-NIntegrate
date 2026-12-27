use v6.d;

unit module Math::NIntegrate::Exceptions;

#| Base exception for Math::NIntegrate.
class X::Math::NIntegrate is Exception {
    has Str $.reason is required;

    method message(--> Str:D) {
        $!reason
    }
}

#| An anticipated problem that the public API may report as a Failure.
class X::Math::NIntegrate::Problem is X::Math::NIntegrate { }

#| An invalid argument supplied to the public API.
class X::Math::NIntegrate::InvalidArguments
        is X::Math::NIntegrate::Problem { }

#| An unrecoverable problem while evaluating an integrand.
class X::Math::NIntegrate::Evaluation
        is X::Math::NIntegrate::Problem { }

#| An evaluation problem caused by a singularity.
class X::Math::NIntegrate::Singularity
        is X::Math::NIntegrate::Evaluation { }

#| An evaluation that produced NaN, Inf, or -Inf.
class X::Math::NIntegrate::NonFinite
        is X::Math::NIntegrate::Evaluation { }

#| An evaluation that did not produce a numerical value.
class X::Math::NIntegrate::NonNumeric
        is X::Math::NIntegrate::Evaluation { }

#| An integration algorithm that could not meet its convergence requirements.
class X::Math::NIntegrate::Convergence
        is X::Math::NIntegrate::Problem { }

#| An implementation error that must always propagate as an exception.
class X::Math::NIntegrate::Internal is X::Math::NIntegrate { }

#| A requested but unimplemented feature.
class X::Math::NIntegrate::NotImplemented
        is X::Math::NIntegrate::Internal { }

#| An internal invariant was violated.
class X::Math::NIntegrate::InvariantViolation
        is X::Math::NIntegrate::Internal { }
