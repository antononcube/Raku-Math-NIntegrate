use v6.d;

use Math::NIntegrate::Exceptions;
use Math::NIntegrate::SampleIssue;
use Math::NIntegrate::Utilities;

class Math::NIntegrate::NumericalFunction {
    has &.function is rw;
    has @.argument-dimensions;
    has @.argument-names;
    has @.last-argument-values;
    has $.working-precision is rw;
    has $.monitor is rw;
    has $.value;

    submethod BUILD(
                    :&!function!,
                    :@!argument-dimensions!,
                    :@!argument-names!,
                    :$!working-precision = Num,
                    :$!monitor = Nil,
                    :$!value = Nil) {
        @!last-argument-values = Whatever xx @!argument-names;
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

    method !sample-issue(@point, Str:D :$reason!, Exception :$cause) {
        return Math::NIntegrate::SampleIssue.new(
                point => @point.Array,
                :$reason,
                :$cause)
            if $cause.defined;

        Math::NIntegrate::SampleIssue.new(point => @point.Array, :$reason)
    }

    method !evaluate-once(@point) {
        my $value;
        my $issue;

        {
            use fatal;

            CATCH {
                when X::Numeric::DivideByZero {
                    $issue = self!sample-issue(
                            @point,
                            reason => 'DivisionByZero',
                            cause => $_);
                    .resume;
                }
                default {
                    .rethrow;
                }
            }

            $value = &!function(|@point);

            if $value ~~ Failure:D {
                $value.self;
                $value.exception.throw;
            }
        }

        return $issue if $issue.defined;

        return self!sample-issue(@point, reason => 'NonNumeric')
            unless $value ~~ Real:D;

        return self!sample-issue(@point, reason => 'ZeroDenominator')
            if $value ~~ Rational && $value.denominator == 0;

        return self!sample-issue(@point, reason => 'NonFinite')
            if $value ~~ Num && ($value.isNaN || $value == Inf || $value == -Inf);

        $value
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

        # Record the requested point, even when the evaluation cannot produce a value.
        @!last-argument-values = @args;
        $!value = Nil;

        my $result = self!evaluate-once(@args);
        $!value = $result unless $result ~~ Math::NIntegrate::SampleIssue;

        $result
    }
}