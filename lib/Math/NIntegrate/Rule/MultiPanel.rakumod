use v6.d;

use Math::NIntegrate::Rule::General;
use Math::NIntegrate::Utilities;
use Data::Transformers;

# Composite design pattern application over 1D integration rules.
# Similar to Math::NIntegrate::Rule::Composite.
class Math::NIntegrate::Rule::MultiPanel
        is Math::NIntegrate::Rule::General {

    # I do not see why the dimension can be Whatever,
    # i.e. determined by the number of components.
    # At moment of this object creation the dimension of the integral should be known.

    has @.components;
    has UInt:D $.number-of-panels is required;

    my $msg1Donly = 'Only one dimensional rules are allowed to be Multipanel rule components.';

    #======================================================
    # Creators
    #======================================================
    submethod BUILD(:@!components, UInt:D :$!number-of-panels) {
    }

    method new(:@components, Int:D :n(:panels(:$number-of-panels))!) {

        die 'The argument $number-of-panels is expected to be an positive integer.'
        unless $number-of-panels > 0;

        if @components.elems > 0 {
            # Check that all components are 1D integration rules

            die 'Only integration rules can be Multipanel rule components.'
            unless @components.all ~~ Math::NIntegrate::Rule::General;

            die $msg1Donly unless @components>>.dimension.max == 1
        }

        self.bless(:@components, :$number-of-panels)
    }

    #======================================================
    # Components management methods
    #======================================================
    #| Add a rule
    method add(Math::NIntegrate::Rule:D $obj) {
        # Check that the rule is 1D
        die $msg1Donly if $obj.dimension > 1;
        @!components.push($obj);
        return self
    }

    #| Remove a rule object
    multi method remove(Math::NIntegrate::Rule:D $obj) {
        @!components .= grep({ $_ !=== $obj });
        return self
    }

    #| Remove a rule at given index
    multi method remove(Int:D $index) {
        @!components = @!components.splice($index, 1);
        return self
    }

    #======================================================
    # Composing methods
    #======================================================

    #| Copy from object
    method copy(Math::NIntegrate::Rule::MultiPanel:D $from,  Bool:D :deep(:deep-copy(:$clone)) = False) {
        # Delegate to parent class
        self.Math::NIntegrate::Rule::General::copy($from, :$clone);

        # The elements of the components array do not need to be cloned
        # because they are just sources of abscissas and weights -- the integration does not happen with them.
        # I.e. their evaluation data attributes (integral, error, last-error-axis) are not used.
        # But to be safer they are cloned if :clone.
        @!components = $clone ?? $from.components !! $from.components>>.clone;

        return self
    }

    method clone(-->Math::NIntegrate::Rule::MultiPanel) {
        Math::NIntegrate::Rule::MultiPanel.new(number-of-panels => $!number-of-panels).copy(self, :clone)
    }

    #======================================================
    # Populate abscissas and weights
    #======================================================

    #| Make the rule data by multipanel line-up of the components abscissas and weights
    method make-rule-data() {

        return if self.abscissas;

        # If the number of panels of the composite rule is greater than the number of components
        # the components array is extended to correspond to the number of panels.
        # Note that components are not cloned, since they are just sources of data.
        if self.number-of-panels > @!components.elems {
            @!components = flat @!components xx ceiling(self.number-of-panels / @!components.elems);
            @!components .= head(self.number-of-panels)
        }

        my @ranges = ((0 .. $!number-of-panels) <</>> $!number-of-panels).rotor(2 => -1);
        self.abscissas = @!components.kv.map( -> $i, $c { rescale($c.abscissas, [0, 1], @ranges[$i]) }).flat;
        my $full-count = self.abscissas.elems;
        self.abscissas .= squish(with => {is-zero($^x - $^y)});
                ;
        if self.abscissas.elems < $full-count {
            my @absc = @!components.map(*.abscissas);
            my @weights = @!components.map(*.weights);
            my @err-weights = @!components.map(*.error-weights);
            my @res-weights = |@weights.head;
            my @res-err-weights = |@err-weights.head;
            for 1 ..^ @absc.elems -> $i {
                if @absc[$i-1].tail == 1 && @absc[$i].head == 0 {
                    @res-weights[*-1] += @weights[$i].head;
                    @res-weights.append(|@weights[$i].tail(*-1));
                    @res-err-weights[*-1] += @err-weights[$i].head;
                    @res-err-weights.append(|@err-weights[$i].tail(*-1));
                } else {
                    @res-weights.append(|@weights[$i]);
                    @res-err-weights.append(|@err-weights[$i])
                }
            }
            self.weights = @res-weights <</>> @absc.elems;
            self.error-weights = @res-err-weights <</>> @absc.elems;
        } else {
            self.weights = @!components.map(*.weights).flat <<*>> (1 / $!number-of-panels);
            self.error-weights = @!components.map(*.error-weights).flat <<*>> (1 / $!number-of-panels);
        }

        return self
    }

    #======================================================
    # Integration
    #======================================================

    # This method just computes the rule data if it is not already computed and delegates to ::General
    method integrate($region) {

        self.make-rule-data();

        self.Math::NIntegrate::Rule::General::integrate($region);

        return self;
    }
}
