use v6.d;

use Math::NIntegrate::Exceptions;
use Math::NIntegrate::SampleIssue;
use Math::NIntegrate::Utilities;

class Math::NIntegrate::NumericalFunction {
    my constant MAX_RECORDED_FAILED_POINTS = 10;

    has &.function is rw;
    has @.argument-dimensions;
    has @.argument-names;
    has @.last-argument-values;
    has @.last-actual-argument-values;
    has $.working-precision is rw;
    has $.monitor is rw;
    has $.value;
    has UInt:D $.evaluation-count = 0;
    has UInt:D $.failed-evaluation-count = 0;
    has UInt:D $.non-finite-count = 0;
    has UInt:D $.perturbed-evaluation-count = 0;
    has @.failed-evaluation-points;

    submethod BUILD(
                    :&!function!,
                    :@!argument-dimensions!,
                    :@!argument-names!,
                    :$!working-precision = Num,
                    :$!monitor = Nil,
                    :$!value = Nil) {
        @!last-argument-values = Whatever xx @!argument-names;
        @!last-actual-argument-values = Whatever xx @!argument-names;
    }

    multi method new(:f(:func(:&function)), :prec(:$working-precision) = Num) {
        my $signature = &function.signature;
        my $num-args = $signature.params.elems;
        my @argument-names = $signature.params.map(*.name);
        my @argument-dimensions = $signature.params.map({ $_.name => $_.slurpy ?? 'List' !! 'Scalar' });
        self.bless(
                :&function,
                :@argument-dimensions,
                :@argument-names,
                :$working-precision,
                monitor => Nil,
                value => Nil
                );
    }

    multi method new(&function, $working-precision = Num) {
        self.new(:&function, :$working-precision)
    }

    #| Synonym of eval
    multi method evaluate(*@args, :$derivative-signs = Whatever) {
        self.eval(@args, :$derivative-signs)
    }

    method !sample-issue(:@requested-point!, :@actual-point!, Str:D :$reason!, Exception :$cause) {
        if @requested-point !eqv @actual-point {
            return Math::NIntegrate::SampleIssue.new(
                    point => @requested-point.Array,
                    actual-point => @actual-point.Array,
                    :$reason,
                    :$cause);
        }

        return Math::NIntegrate::SampleIssue.new(
                point => @requested-point.Array,
                :$reason,
                :$cause)
            if $cause.defined;

        Math::NIntegrate::SampleIssue.new(point => @requested-point.Array, :$reason)
    }

    method !evaluate-once(:@requested-point!, :@actual-point!) {
        my $value;
        my $issue;

        {
            use fatal;

            CATCH {
                when X::Numeric::DivideByZero {
                    $issue = self!sample-issue(
                            :@requested-point,
                            :@actual-point,
                            reason => 'DivisionByZero',
                            cause => $_);
                    .resume;
                }
                default {
                    .rethrow;
                }
            }

            $value = &!function(|@actual-point);

            if $value ~~ Failure:D {
                $value.self;
                $value.exception.throw;
            }
        }

        return $issue if $issue.defined;

        return self!sample-issue(:@requested-point, :@actual-point, reason => 'NonNumeric')
        unless $value ~~ Real:D;

        return self!sample-issue(:@requested-point, :@actual-point, reason => 'ZeroDenominator')
        if $value ~~ Rational && $value.denominator == 0;

        return self!sample-issue(:@requested-point, :@actual-point, reason => 'NonFinite')
        if $value ~~ Num && ($value.isNaN || $value == Inf || $value == -Inf);

        $value
    }

    method !evaluate-at(:@requested-point!, :@actual-point!, Bool:D :$perturbed = False) {
        @!last-argument-values = @requested-point;
        @!last-actual-argument-values = @actual-point;
        $!value = Nil;
        $!evaluation-count++;
        $!perturbed-evaluation-count++ if $perturbed;

        my $result = self!evaluate-once(:@requested-point, :@actual-point);
        if $result ~~ Math::NIntegrate::SampleIssue {
            self!record-sample-issue($result);
        } else {
            $!value = $result;
        }

        $result
    }

    method !record-sample-issue(Math::NIntegrate::SampleIssue:D $issue) {
        $!failed-evaluation-count++;
        $!non-finite-count++ if $issue.reason eq 'NonFinite';

        if @!failed-evaluation-points.elems < MAX_RECORDED_FAILED_POINTS {
            @!failed-evaluation-points.push($issue.point.Array);
        }
    }

    #| Evaluate the numerical function at a given point.
    #| Returns a real number or a C<Math::NIntegrate::SampleIssue>.
    multi method eval(*@args, :$derivative-signs = Whatever) {
        unless $derivative-signs ~~ Whatever ||
                $derivative-signs ~~ Positional:D && $derivative-signs.elems == @args.elems {
            X::Math::NIntegrate::InvalidArguments.new(
                    reason => 'The named argument $derivative-signs is expected to be Whatever' ~
                            ' or a positional value with one sign per positional argument.'
            ).throw;
        }

        self!evaluate-at(requested-point => @args.Array, actual-point => @args.Array)
    }

    #| Evaluate a recovery point while retaining the requested point in diagnostics.
    method evaluate-perturbed(:@requested-point!, :@actual-point!) {
        self!evaluate-at(:@requested-point, :@actual-point, :perturbed)
    }
}
