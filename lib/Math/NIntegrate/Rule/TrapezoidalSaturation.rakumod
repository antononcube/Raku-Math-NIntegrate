use v6.d;

use Math::NIntegrate::Utilities;
use Math::NIntegrate::Rule::General;
use Math::NIntegrate::Rule::Trapezoidal;
use Math::NIntegrate::Rule::Cartesian;

# Should it inherit ::Rule::General or ::Rule::Trapezoidal ?

class Math::NIntegrate::Rule::TrapezoidalSaturation
        is Math::NIntegrate::Rule::General {

    has $.points is required;
    has Bool:D $.romberg-quadrature = True;

    submethod BUILD(UInt:D :$!points, :$working-precision = Num, :$!romberg-quadrature = True) {
    }

    multi method new($points, $working-precision = Num, :romberg(:$romberg-quadrature) = True) {
        self.bless(:$points, :$working-precision, :$romberg-quadrature)
    }

    multi method new(:$points, :$working-precision = Num, :romberg(:$romberg-quadrature) = True) {
        self.bless(:$points, :$working-precision, :$romberg-quadrature)
    }

    # It is assumed that $region has finite boundaries if ::TrapezoidalMD is invoked via &nintegrate (and ::Builder).
    # But if the TrapezoidalMD object is created ad hoc, then finite ranges verification has to be done.
    method trap-step($region, UInt:D $n) {
        my %bounds = max => (1 xx $region.dimension).Array, min => (0 xx $region.dimension).Array;
        my @h = |((%bounds<max> <<->> %bounds<min>) <</>> ($n - 1));
        my @absc;
        my @weights;
        for ^$region.dimension -> $i {
            my @localAbsc = %bounds<min>[$i], %bounds<min>[$i] + @h[$i] ... %bounds<max>[$i];
            @absc[$i] = @localAbsc;

            my @localWeights = @h[$i] xx @localAbsc.elems;
            @localWeights[0] *= 1/2;
            @localWeights[*-1] *= 1/2;
            @weights[$i] = @localWeights
        }

        @absc = $region.dimension > 1 ?? |cross(|@absc>>.Array) !! |@absc.head.map({ [$_,] });
        @weights = $region.dimension > 1 ?? cross(|@weights>>.Array).map({ [*] |$_ }) !! |@weights.head;

        my $est = (^@absc.elems).map({ $region.eval-integrand(@absc[$_]) * @weights[$_] }).sum;

        return ($est, $est.abs, $n)
    }

    method trap-step1D($region, Numeric:D $old-estimate, Numeric:D $old-error, UInt:D $old-n) {
        my $n = 2 * $old-n - 1;
        my $h = 1 / ($n - 1);

        my @absc = $h, 3 * $h ... 1 - $h;

        @absc = |@absc.map({ [$_,] });
        my $est = @absc.map({ $region.eval-integrand($_) }).sum * $h + $old-estimate / 2;

        if $!romberg-quadrature {
            $est = (4 * $est - $old-estimate) / 3
        }

        return ($est, abs($est - $old-estimate), $n)
    }

    method trap-stepMD($region, Numeric:D $old-estimate, Numeric:D $old-error, UInt:D $old-n) {
        my $n = 2 * $old-n - 1;

        my @components = Math::NIntegrate::Rule::Trapezoidal.new($old-n, :$!romberg-quadrature, working-precision => self.working-precision );
        my $rule = Math::NIntegrate::Rule::Cartesian.new(:@components, dimension => $region.dimension);

        $rule.make-rule-data();
        my @values = |$rule.abscissas.map({ $region.eval-integrand($_) });
        my $est = (@values <<*>> $rule.weights).sum;

        # Not using the "built-in" rule estimate
        #my $err = (@values <<*>> $rule.error-weights.head).sum.abs;

        my $err = abs($est - $old-estimate);

        return ($est, $err, $n)
    }

    method integrate($region) {

        my ($estimate, $error, $n);
        $estimate = $region.reuse-values<estimate> // Nil;
        $error = $region.reuse-values<error> // 0;
        $n = $region.reuse-values<n> // 0;

        self.last-abscissas = [];
        self.last-values = [];

        my @new = do if $n == 0 {
            $region.dimension == 1
                    ?? self.trap-step($region, $!points)
                    !! self.trap-stepMD($region, 0, 0, $!points);
        } else {
            $region.dimension == 1
                    ?? self.trap-step1D($region, $estimate, $error, $n)
                    !! self.trap-stepMD($region, $estimate, $error, $n);
        }

        $region.reuse-values = %(estimate => @new[0], error => @new[1], n => @new[2]);

        self.integral = @new[0];
        self.error = @new[1];
        self.largest-error-axis = 0; # does not play a role of TrapezoidalSaturation

        return self
    }

    # The "mini strategy" method integrate-full should take working precision
    # or tolerance as an argument, in order to figure out when to stop improving the estimate.

    #| Full, on the spot integration. (I.e. a "mini" strategy.)
    method integrate-full($region, Numeric:D :$tolerance = 10e-10, UInt:D :$max-recursion = 7, Bool:D :p(:$pairs) = True) {

        my $n = $!points;
        my @res =
                $region.dimension == 1
                ?? self.trap-step($region, $!points)
                !! self.trap-stepMD($region, 0, 0, $!points);

        my $estimate = @res[0];
        my $error = @res[1];
        my $k = 0;

        loop {
            @res = $region.dimension == 1
                    ?? self.trap-step1D($region, $estimate, $error, $n)
                    !! self.trap-stepMD($region, $estimate, $error, $n);
            $k++;

            $estimate = @res[0];
            $error = @res[1];
            $n = @res[2];

            last if $k >= $max-recursion;
            last unless abs($estimate) * $tolerance <= abs($error);
        }

        note "The Trapezoidal rule method integrate-full failed to converge to prescribed accuracy after $max-recursion interated refinements."
        if $k >= $max-recursion;

        return $estimate
    }
}
