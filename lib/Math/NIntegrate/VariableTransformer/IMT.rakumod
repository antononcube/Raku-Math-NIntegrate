use v6.d;

use Math::NIntegrate::VariableTransformer;
use Math::NIntegrate::Utilities;
use Math::NIntegrate::Codes;

#| Iri, Moriguti and Takesawa transformation
class Math::NIntegrate::VariableTransformer::IMT
        is Math::NIntegrate::VariableTransformer {

    has @.derivatives;

    our subset TuningParameter of Real:D where { 0 < $_ < Inf }

    has TuningParameter $.a = 10;
    has TuningParameter $.p = 1;

    method clone(-->Math::NIntegrate::VariableTransformer::IMT) {
        Math::NIntegrate::VariableTransformer::IMT.new(region => self.region, :$!a, :$!p).copy(self, :clone)
    }

    method set-transform-axis(UInt:D $i) {
        self.transforms[$i] = -> $point, $min, $max { self!singfin-fin-transform($point, $min, $max) }
    }

    method drop-transform-axis(UInt:D $i) {
        self.transforms[$i] = WhateverCode
    }

    method !singfin-fin-transform(
            Numeric:D $point,
            Numeric:D $min, Numeric:D $max
            -->Map) {
        return %(point => $min, jacobian => 0) if $point == 0;

        my $width = $max - $min;
        return %(point => $max, jacobian => $width * $!a * $!p) if $point == 1;

        my $inverse = numerical(1 / $point, self.working-precision);
        my $inverse-power = $!p == 1 ?? $inverse !! $inverse ** $!p;
        my $scaled-point = exp($!a * (1 - $inverse-power));
        return %(point => $min, jacobian => 0) if $scaled-point == 0;

        return %(
                point => $min + $width * $scaled-point,
                jacobian => $width * $scaled-point * $inverse-power * $inverse * $!a * $!p
        )
    }

    method !fin-singinf-transform(Numeric:D $point, Numeric:D $min, Numeric:D $max -->Map) {!!!}

    method !singfin-inf-transform(Numeric:D $point, Numeric:D $min, Numeric:D $max -->Map) {!!!}

    # Similar as Infinite.
    # When IMT is added to the Composite stack, the axis for which IMT is applied is specified.
    # Additional IMT applications (for other axes) use that stack object.
    method transform(
            :@point is copy,
            :$jacobian is copy,
            Bool:D :fb(:$functional-bounds) = False,
            :$context = Nil,
            :$axis = Nil
            --> Map:D) {
        # From context or its own?
        #my %orig-bounds = self.get-original-bounds(:$context);
        my %orig-bounds = self.get-original-bounds;

        # Derivative signs are used to known in which
        # direction to make a step back from singular points.
        if @!derivatives.elems == 0 {
            @!derivatives = 0 xx %orig-bounds<min>.elems
        }

        if $functional-bounds || (%orig-bounds.values.flat(:hammer).any ~~ Callable:D) {
            die 'For functional boundaries computations $axis is expected to be a non-negative integer within the integral dimensions.'
            unless $axis ~~ Int:D && 0 ≤ $axis < %orig-bounds<min>.elems;

            # IMT transformation for a single axis
            my %res = :@point, :$jacobian;
            with self.transforms[$axis] {

                my $min = self.min-original-bounds[$axis];
                $min = $min(|@point.head($axis)) if $min ~~ Callable:D;

                my $max = self.max-original-bounds[$axis];
                $max = $max(|@point.head($axis)) if $max ~~ Callable:D;

                my %h = self.transforms[$axis](@point[$axis], $min, $max);

                %res<point>[$axis] = %h<point>;
                %res<jacobian> = %res<jacobian> * %h<jacobian>;
                @!derivatives[$axis] = %h<jacobian>;
            }
            return %res

        } else {
            my %res = :@point, :$jacobian;
            for ^self.min-original-bounds.elems -> $i {
                with self.transforms[$i] {
                    my %h = self.transforms[$i](@point[$i], %orig-bounds<min>[$i], %orig-bounds<max>[$i]);
                    %res<point>[$i] = %h<point>;
                    %res<jacobian> = %res<jacobian> * %h<jacobian>;
                    @!derivatives[$i] = %h<jacobian>;
                }
            }
            return %res
        }
    }
}
