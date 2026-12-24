use v6.d;

use Math::NIntegrate::Rule::General;
use Math::NIntegrate::Rule::Compositish;
use Math::NIntegrate::Utilities;
use Data::Transformers;

# Composite design pattern application over 1D integration rules.
# Similar to Math::NIntegrate::Rule::Composite.
class Math::NIntegrate::Rule::MultiPanel 
        does Math::NIntegrate::Rule::Compositish
        is Math::NIntegrate::Rule::General {
    
    has UInt:D $.number-of-panels is required;
    
    #======================================================
    # Creators
    #======================================================
    submethod BUILD(:@components, UInt:D :$!number-of-panels) {
        self.components = |@components;
    }

    method new(:@components, Int:D :n(:panels(:$number-of-panels))!) {

        die 'The argument $number-of-panels is expected to be an positive integer.'
        unless $number-of-panels > 0;

        if @components.elems > 0 {
            # Check that all components are 1D integration rules

            die 'Only integration rules can be Multipanel rule components.'
            unless @components.all ~~ Math::NIntegrate::Rule::General;

            die self.msg1Donly unless @components>>.dimension.max == 1
        }

        self.bless(:@components, :$number-of-panels)
    }
    
    #======================================================
    # Composing methods
    #======================================================
    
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
        if self.number-of-panels > self.components.elems {
            self.components = flat self.components xx ceiling(self.number-of-panels / self.components.elems);
            self.components .= head(self.number-of-panels)
        }

        my @ranges = ((0 .. $!number-of-panels) <</>> $!number-of-panels).rotor(2 => -1);
        self.abscissas = self.components.kv.map( -> $i, $c { rescale($c.abscissas, [0, 1], @ranges[$i]) }).flat;
        my $full-count = self.abscissas.elems;
        self.abscissas .= squish(with => {is-zero($^x - $^y, tolerance => $MACHINE_EPSILON / 2e0)});
                ;
        if self.abscissas.elems < $full-count {
            my @absc = self.components.map(*.abscissas);
            my @weights = self.components.map(*.weights);
            my @err-weights = self.components.map(*.error-weights);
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
            self.weights = self.components.map(*.weights).flat <<*>> (1 / $!number-of-panels);
            self.error-weights = self.components.map(*.error-weights).flat <<*>> (1 / $!number-of-panels);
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
