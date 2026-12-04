use v6.d;

use Math::NIntegrate::Rule::General;
use Math::NIntegrate::Rule::Compositish;

# Composite design pattern application over 1D integration rules.
class Math::NIntegrate::Rule::Cartesian
        does Math::NIntegrate::Rule::Compositish
        is Math::NIntegrate::Rule::General {

    # I do not see why the dimension can be Whatever,
    # i.e. determined by the number of components.
    # At the moment of this object creation the dimension of the integral should be known.

    #======================================================
    # Creators
    #======================================================
    submethod TWEAK(:@components, :$dimension) {
        self.dimension = $dimension
    }

    method new(:@components, :dim(:$dimension) is copy = Whatever) {

        die 'The argument $dimension is expected to be an integer greater than 1 or Whatever.'
        unless $dimension.isa(Whatever) || $dimension > 1;

        if $dimension.isa(Whatever) {
            die 'If $dimension is Whatever the Cartesian rule creation with less than 2 components is not allowed.'
            unless @components.elems > 1;
            $dimension = @components.elems
        }

        if @components.elems > 0 {
            # Check that all components are 1D integration rules

            die 'Only integration rules can be Cartesian rule components.'
            unless @components.all ~~ Math::NIntegrate::Rule::General;

            die self.msg1Donly unless @components>>.dimension.max == 1
        }

        self.bless(:@components, :$dimension)
    }
    
    #======================================================
    # Composing methods
    #======================================================
    
    method clone(-->Math::NIntegrate::Rule::Cartesian) {
        Math::NIntegrate::Rule::Cartesian.new(dimension => $.dimension).copy(self, :clone)
    }

    #======================================================
    # Populate abscissas and weights
    #======================================================

    #| Make the rule data by Cartesian product of the components abscissas and weights
    method make-rule-data() {

        return if self.abscissas;

        # If the dimension of the composite rule is greater than the number of components
        # the components array is extended to correspond to the dimension.
        # Note that components are not cloned, since they are just sources of data.
        if self.dimension > self.components.elems {
            self.components = flat self.components xx ceiling(self.dimension / self.components.elems);
            self.components .= head(self.dimension)
        }

        self.abscissas = cross(|self.components.map(*.abscissas));
        self.weights = cross(|self.components.map(*.weights)).map({ [*] |$_ });

        # Make error weights for each dimension
        self.error-weights = (^self.dimension).map({
            my @w = self.components.map(*.weights);
            @w[$_] = self.components[$_].error-weights;
            cross(|@w.List).map({ [*] |$_ }).List
        });

        return self
    }

    #======================================================
    # Integration
    #======================================================

    method integrate($region) {

        self.make-rule-data();

        self.Math::NIntegrate::Rule::General::integrate($region);

        # This already computed and stored in self.integral
        # my $integralLocal = sum(self.last-values <<*>> self.weights);
        my @errors = self.error-weights.map({ sum(self.last-values <<*>> $_).abs });

        #self.integral = $integralLocal;
        self.error = @errors.head;
        self.largest-error-axis = @errors.max(:k).head;

        return self;
    }
}
