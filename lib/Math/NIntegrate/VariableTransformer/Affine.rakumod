use v6.d;

use Math::NIntegrate::VariableTransformer;
use Math::NIntegrate::Utilities;

class Math::NIntegrate::VariableTransformer::Affine
        is Math::NIntegrate::VariableTransformer {

    method clone(-->Math::NIntegrate::VariableTransformer::Affine) {
        Math::NIntegrate::VariableTransformer::Affine.new(region => self.region).copy(self, :clone)
    }

    method transform(
            :@point is copy,
            :$jacobian is copy,
            Bool:D :fb(:$functional-bounds) = False,
            :$context = Nil,
            :$axis= Nil
            --> Map:D) {
        # If the Affine object has a context (most likely, a Composite object)
        # then the transform boundaries of the context object are used.
        my %bounds = self.get-transform-bounds(:$context);

        X::Math::NIntegrate::Internal.new(reason => 'DIMENSIONS_DO_NOT_MATCH: for point argument and boundary').throw
        if @point.elems != %bounds<min>.elems;

        if $functional-bounds || (%bounds.values.flat(:hammer).any ~~ Callable:D) {
            die 'For functional boundaries computations $axis is expected to be a non-negative integer within the integral dimensions.'
            unless $axis ~~ Int:D && 0 ≤ $axis < %bounds<min>.elems;

            # Affine transformation for a single axis, with Callable boundaries evaluation first
            my $min = %bounds<min>[$axis] ~~ Callable ?? %bounds<min>[$axis](|@point.head($axis)) !! %bounds<min>[$axis];
            my $max = %bounds<max>[$axis] ~~ Callable ?? %bounds<max>[$axis](|@point.head($axis)) !! %bounds<max>[$axis];

            my %calc = Math::NIntegrate::Utilities::length-calc($min, $max, :!mid-point, working-precision => self.working-precision);
            my @res-point = @point;
            @res-point[$axis] = %calc<min> + @point[$axis] * %calc<length>;
            my $res-jacobian = $jacobian * %calc<jacobian>;
            return %(point => @res-point, jacobian => $res-jacobian)

        } else {
            # Affine transformation for all axes
            my %calc = Math::NIntegrate::Utilities::length-calc-md(%bounds<min>, %bounds<max>, :!mid-point, working-precision => self.working-precision);
            my @res-point = @point.kv.map(-> $i, $p {%calc<min>[$i] + ($p * %calc<length>[$i])});
            my $res-jacobian = $jacobian * %calc<jacobian>;
            return %(point => @res-point, jacobian => $res-jacobian)
        }
    }

    method transform-en-bloc(
            :@points where @points.all ~~ (Array:D | List:D | Seq:D),
            :$jacobian is copy,
            Bool:D :fb(:$functional-bounds) = False,
            :$context = Nil,
            :$axis= Nil
            --> Map:D) {
        # If the Affine object has a context (most likely, a Composite object)
        # then the transform boundaries of the context object are used.
        my %bounds = self.get-transform-bounds(:$context);

        # Should all points be checked?
        X::Math::NIntegrate::Internal.new(reason => 'DIMENSIONS_DO_NOT_MATCH: for point argument and boundary').throw
        if @points.head.elems != %bounds<min>.elems;

        if $functional-bounds || (%bounds.values.flat(:hammer).any ~~ Callable:D) {
            die 'INCORRECT_ARGUMENTS: Affine en bloc works only with constant ranges.'
        } else {
            # Affine transformation for all axes
            my %calc = Math::NIntegrate::Utilities::length-calc-md(%bounds<min>, %bounds<max>, :!mid-point, working-precision => self.working-precision);
            # This can be optimized using Math::SparseMatrix::Native
            my @res-points = @points.map({ %calc<min> <<+>> ($_ <<*>> %calc<length>) });
            my $res-jacobian = $jacobian * %calc<jacobian>;
            return %(points => @res-points, jacobian => $res-jacobian)
        }
    }
}
