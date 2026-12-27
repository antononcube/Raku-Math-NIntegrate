use v6.d;

#| A recoverable problem encountered while evaluating an integrand at a sample point.
#| This is an ordinary value object, rather than a Failure or exception.
#| Integration rules and strategies can therefore decide whether to retry, subdivide, 
#| or report the unsuccessful sample.
class Math::NIntegrate::SampleIssue {

    #| The point requested by the integration rule.
    has @.point is required;

    #| A machine-readable classification, such as C<DivisionByZero> or C<NonFinite>.
    has Str:D $.reason is required;

    #| The recognized numerical exception, when evaluation raised one.
    has Exception $.cause;

    #| The point actually evaluated when a recovery policy perturbed C<@.point>.
    has @.actual-point;
}