use v6.d;

use Math::NIntegrate::Rule;
use Math::NIntegrate::Rule::General;

role Math::NIntegrate::Rule::Compositish {

    has @.components;

    #======================================================
    # Helpers
    #======================================================

    method msg1Donly () {
        "Only one dimensional rules are allowed to be {self.WHAT} rule components."
    }

    #======================================================
    # Components management methods
    #======================================================
    #| Add a rule
    method add(Math::NIntegrate::Rule:D $obj) {
        # Check that the rule is 1D
        die self.msg1Donly if $obj.dimension > 1;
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
    method copy(Math::NIntegrate::Rule::General:D $from,  Bool:D :deep(:deep-copy(:$clone)) = False) {
        # Delegate to parent class
        self.Math::NIntegrate::Rule::General::copy($from, :$clone);

        # The elements of the components array do not need to be cloned
        # because they are just sources of abscissas and weights -- the integration does not happen with them.
        # I.e. their evaluation data attributes (integral, error, last-error-axis) are not used.
        # But to be safer they are cloned if :clone.
        @!components = $clone ?? $from.components !! $from.components>>.clone;

        return self
    }

    # Should be done in the
    #method clone(-->Math::NIntegrate::Rule::XXX) {
    #    Math::NIntegrate::Rule::XXX.new(...).copy(self, :clone)
    #}
}
