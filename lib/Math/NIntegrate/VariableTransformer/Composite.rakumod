use v6.d;

use Math::NIntegrate::VariableTransformer;
use Math::NIntegrate::VariableTransformer::Affine;
use Math::NIntegrate::VariableTransformer::Infinite;
use Math::NIntegrate::Region;

class Math::NIntegrate::VariableTransformer::Composite
        is Math::NIntegrate::VariableTransformer {
    #| Stack of Math::NIntegrate::VariableTransformer objects
    has Math::NIntegrate::VariableTransformer @.stack;
    has Math::NIntegrate::VariableTransformer::Affine $.vtAffine;

    #======================================================
    # Creators
    #======================================================
    submethod TWEAK(*%args) {
        # Should Composite be made to always have a region object?
         without self.region {
             X::Math::NIntegrate::Internal.new(reason => 'MISSING_OBJECT: composite variable transformer initialized without region object').throw
         }

        # Composite always uses the Affine variable transformer
        # in order to put the rule abscissas within the boundaries of region.
        $!vtAffine = Math::NIntegrate::VariableTransformer::Affine.new;

        # Initially, all variable transformers in the stack were envisioned to have this object as context.
        # The method get-region() is going return this object's region.
        # But doing this here produces a hang.
        # for @!stack -> $vt { $vt.context = self }
    }

    multi method new(Math::NIntegrate::Region:D $region, *%args) {
        self.bless(:$region, |%args.grep(*.key ne 'region').Hash)
    }

    multi method new(Math::NIntegrate::Region:D :$region, *%args) {
        self.bless(:$region, |%args.grep(*.key ne 'region').Hash)
    }

    #======================================================
    # Stack management methods
    #======================================================
    #| Add a transformer
    method add(Math::NIntegrate::VariableTransformer:D $obj) {

        # Should the check of dimensions be between regions or transform min/max boundaries?
        # if $obj.get-region.dimension != self.region.dimension {
        if $obj.min-original-bounds.elems != self.region.dimension {
            X::Math::NIntegrate::Internal.new(reason => 'DIMENSIONS_DO_NOT_MATCH: Non-equal dimension when adding a variable transformer.').throw
        }

        if @!stack.elems > 0 {
            $obj.min-original-bounds = @!stack.tail.min-transform-bounds;
            $obj.max-original-bounds = @!stack.tail.max-transform-bounds;
        }

        @!stack.push($obj);
        #$obj.context = self;

        return self
    }

    #| Remove a transformer object
    multi method remove(Math::NIntegrate::VariableTransformer:D $obj) {
        @!stack .= grep({ $_ !=== $obj });
        return self
    }

    #| Remove a transformer at given index
    multi method remove(Int:D $index) {
        @!stack = @!stack.splice($index, 1);
        return self
    }

    #======================================================
    # Composing methods
    #======================================================

    #| Copy from object
    method copy(Math::NIntegrate::VariableTransformer::Composite:D $from,  Bool:D :deep(:deep-copy(:$clone)) = False) {
        # Delegate to parent class
        self.Math::NIntegrate::VariableTransformer::copy($from, :$clone);

        # No need to copy the Affine object
        # The stack is always cloned
        @!stack = $from.stack>>.clone;

        return self
    }

    method clone(-->Math::NIntegrate::VariableTransformer::Composite) {
        # No need to clone the Affine object
        Math::NIntegrate::VariableTransformer::Composite.new(region => self.region).copy(self, :clone)
    }

    method get-original-bounds(-->Map:D) {
        return @!stack.elems
                ?? @!stack.tail.get-original-bounds
                !! self.Math::NIntegrate::VariableTransformer::get-original-bounds
    }

    method get-transform-bounds(-->Map:D) {
        return @!stack.elems
                ?? @!stack.tail.get-transform-bounds
                !! self.Math::NIntegrate::VariableTransformer::get-transform-bounds
    }

    #| Set min transformation bound(s)
    method set-min-transform-bound(UInt:D $axis, Numeric:D $value) {
        @!stack.tail.min-transform-bounds[$axis] = $value;
        return self
    }

    #| Set max transformation bound(s)
    method set-max-transform-bound(UInt:D $axis, Numeric:D $value) {
        @!stack.tail.max-transform-bounds[$axis] = $value;
        return self
    }

    #| Set min original bound(s)
    method set-min-original-bound(UInt:D $axis, Numeric:D $value) {
        @!stack.tail.min-original-bounds[$axis] = $value;
        return self
    }

    #| Set max original bound(s)
    method set-max-original-bound(UInt:D $axis, Numeric:D $value) {
        @!stack.tail.max-original-bounds[$axis] = $value;
        return self
    }

    method get-scale(-->Numeric:D) {
        return reduce({$^a * $^b.scale}, self.scale, |@!stack>>.scale )
    }

    method transform(
            :@point is copy,
            :$jacobian is copy,
            Bool:D :fb(:$functional-bounds) is copy = False,
            :$context = Nil,
            :$axis = Whatever
            --> Map:D) {

        # The boundaries are not needed per se -- just the dimension.
        # The dimension can be taken from the region object, but then
        # any variable transformers would be expected to have a region object.
        # Using the boundaries length makes the code more universal.
        my %bounds = self.get-transform-bounds(:$context);

        $jacobian = 1;

        # Functional boundaries
        # We can verify that:
        # - dimension is higher than 1,
        # - the first range is with numbers
        # - at least one of the boundaries has a Callable
        # We have to match the variables and/or the arity of the callables.
        # This probably means using NumericalFunction objects for callable boundaries.

        # Special treatment is needed for functional boundaries
        $functional-bounds = self.has-functional-bounds;
        if $functional-bounds {

            # Should it be imposed that $variable-index is Whatever or Nil for Composite?
            # This means that Composite objects are not components in other Composite objects.
            X::Math::NIntegrate::Internal.new(reason => 'For functional boundaries computations $axis is expected to be Whatever for the composite variable transformer.').throw
            unless $axis.isa(Whatever);

            for ^%bounds<min>.elems -> $i {
                # Essentially the same code as the one constant boundaries
                # except it is in a loop and defined $axis
                if $.vtAffine {
                    # Affine transform is multidimensional
                    my %res = $.vtAffine.transform(:@point, :$jacobian, context => self, axis => $i, :$functional-bounds);
                    @point = |%res<point>;
                    $jacobian = %res<jacobian>
                }

                # Apply the stack of transformations in reverse order
                for @!stack.reverse -> $vt {
                    my %res = $vt.transform(:@point, :$jacobian, context => self, axis => $i, :$functional-bounds);
                    @point = |%res<point>;
                    $jacobian = %res<jacobian>
                }
            }

        } else {
            # Affine transformation is always done with Composite
            if $.vtAffine {
                # Affine transform is multidimensional
                my %res = $.vtAffine.transform(:@point, :$jacobian, context => self, :!functional-bounds);
                @point = |%res<point>;
                $jacobian = %res<jacobian>
            }

            # Apply the stack of transformations in reverse order
            for @!stack.reverse -> $vt {
                my %res = $vt.transform(:@point, :$jacobian, context => self, :!functional-bounds);
                @point = |%res<point>;
                $jacobian = %res<jacobian>
            }
        }

        return %(:@point, :$jacobian)
    }
}
