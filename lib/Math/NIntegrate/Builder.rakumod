use v6.d;

# Preprocessing
use Math::NIntegrate::Spec;

# Core classes
use Math::NIntegrate::Region;
use Math::NIntegrate::NumericalFunction;
use Math::NIntegrate::VariableTransformer::Composite;

# Strategies
use Math::NIntegrate::Strategy;
use Math::NIntegrate::Strategy::AdaptiveMonteCarlo;
use Math::NIntegrate::Strategy::AdaptiveQuasiMonteCarlo;
use Math::NIntegrate::Strategy::DoubleExponential;
use Math::NIntegrate::Strategy::GlobalAdaptive;
use Math::NIntegrate::Strategy::LocalAdaptive;
use Math::NIntegrate::Strategy::MonteCarlo;
use Math::NIntegrate::Strategy::QuasiMonteCarlo;
use Math::NIntegrate::Strategy::Trapezoidal;
use Math::NIntegrate::Strategy::UnitCubeRescaling;

# Rules
use Math::NIntegrate::Rule;
use Math::NIntegrate::Rule::Cartesian;
use Math::NIntegrate::Rule::ClenshawCurtis;
use Math::NIntegrate::Rule::DoubleExponential;
use Math::NIntegrate::Rule::GaussKronrod;
use Math::NIntegrate::Rule::LobattoKronrod;
use Math::NIntegrate::Rule::MonteCarlo;
use Math::NIntegrate::Rule::MultiDimensional;
use Math::NIntegrate::Rule::MultiPanel;
use Math::NIntegrate::Rule::NewtonCotes;
use Math::NIntegrate::Rule::Trapezoidal;
use Math::NIntegrate::Rule::TrapezoidalSaturation;

class Math::NIntegrate::Builder {

    has Math::NIntegrate::Strategy $.strategy;

    #------------------------------------------------------
    #| Make the region ranges from a normalized ranges data.
    method make-region-ranges(%normalized-ranges) {
        # Similar derivation of ranges for regions-in-a-grid is done in Region::divide.

        if %normalized-ranges.elems == 1 {
            my %h = %normalized-ranges.values.head;
            my @bounds = %h<inner-points> ?? [%h<min>, |%h<inner-points>, %h<max>] !! [%h<min>, %h<max>];
            return @bounds.map({ ($_,) }).rotor(2 => -1)
        }

        # For each axis form partition pairs
        my @range-pairs = %normalized-ranges.values.sort(*<index>).map({
            my @bounds = $_<inner-points> ?? [$_<min>, |$_<inner-points>, $_<max>] !! [$_<min>, $_<max>];
            @bounds.rotor(2 => -1)
        });

        @range-pairs = @range-pairs.elems > 1 ?? |cross(|@range-pairs>>.Array) !! |@range-pairs.head.map({ [$_,] });

        # Transpose
        @range-pairs = |@range-pairs.map({ zip(|$_>>.Array)>>.List });

        return @range-pairs
    }

    #------------------------------------------------------
    #| Make variable transformer composite
    method make-variable-transformer-composite(
            :$region,
            :$working-precision = Num
            --> Math::NIntegrate::VariableTransformer::Composite:D) {

        my $obj = Math::NIntegrate::VariableTransformer::Composite.new(:$region);

        # Should the stack have at least one variable transformer?
        # The Infinite transform can be seen as finite-range proxy of the region.
        # The Affine transform is for mapping or the finite boundaries to integration rules [0, 1] abscissas ranges.

        my @min-original-bounds = $region.min;
        my @max-original-bounds = $region.max;
        my $vtInf = Math::NIntegrate::VariableTransformer::Infinite.new(:@min-original-bounds, :@max-original-bounds, :$working-precision);
        $obj.add($vtInf);
        return $obj
    }

    #------------------------------------------------------
    #| Make variable transformer double exponential
    method make-variable-transformer-double-exponenital(
            :$region,
            :$working-precision = Num
            --> Math::NIntegrate::VariableTransformer::DoubleExponential:D) {

        my @min-original-bounds = $region.min;
        my @max-original-bounds = $region.max;
        my @min-transform-bounds = -Inf xx $region.min.elems;
        my @max-transform-bounds = Inf xx $region.min.elems;
        my $obj = Math::NIntegrate::VariableTransformer::DoubleExponential.new(
                :$region,
                :@min-original-bounds,
                :@max-original-bounds,
                :@min-transform-bounds,
                :@max-transform-bounds,
                :$working-precision
                );
        return $obj
    }

    #------------------------------------------------------
    #| Make region
    method make-region(
            Math::NIntegrate::NumericalFunction:D $numerical-function,
            @min,
            @max,
            :$rule = Nil,
            :$working-precision = Num
            --> Math::NIntegrate::Region) {

        X::Math::NIntegrate::Internal.new(reason => 'DIMENSIONS_DO_NOT_MATCH: region boundaries dimensions do not match.').throw
        if @min.elems != @max.elems;

        # First a region object is made
        my $region = Math::NIntegrate::Region.new(:$numerical-function, :@min, :@max, :$rule, dimension => @min.elems);

        my $var-trans = do if $rule ~~ Math::NIntegrate::Rule::DoubleExponential {
            self.make-variable-transformer-double-exponenital(:$region)
        } else {
            # Variable transformer (Composite) is made with $region
            self.make-variable-transformer-composite(:$region);
        }
        # Variable transformer object is set in $region
        $region.variable-transformer = $var-trans;

        return $region
    }

    #------------------------------------------------------
    #| Make numerical function
    method make-numerical-function(
            &function,
            :$working-precision = Num,
            --> Math::NIntegrate::NumericalFunction:D) {

        # Numerical function
        my $nf = Math::NIntegrate::NumericalFunction.new(:&function, $working-precision);

        return $nf
    }

    #-------------------------------------------------------------------------
    #| Rescale regions to unit cubes
    method rescale-to-unit-cubes(
            Math::NIntegrate::Strategy::UnitCubeRescaling:D $decorator
            -->Math::NIntegrate::Strategy::UnitCubeRescaling) {
        # Ideally this method should be in ::Strategy::UnitCubeRescaling.
        # but that would introduce circular references.
        # In any case, it is a good "building part" method.

        # For each region transform the integrand and ranges
        my @newRegions = do for $decorator.component.regions -> $reg {
            my &integrand = $reg.numerical-function.function;
            my @ranges = zip($reg.numerical-function.argument-names, $reg.min, $reg.max);

            my %res = $decorator.ranges-to-cube(:&integrand, :@ranges, :eval);

            my $nf = Math::NIntegrate::NumericalFunction.new(%res<integrand>);
            my @min = %res<ranges>.map(*.head);
            my @max = %res<ranges>.map(*.tail);
            my $working-precision = $reg.variable-transformer.working-precision;

            # Doing this in ::Strategy::UnitCubeRescaling would introduce a circular dependency.
            my $newReg = self.make-region($nf, @min, @max, rule => $reg.rule, :$working-precision);
        }

        $decorator.component.regions = |@newRegions;
        return $decorator
    }

    #-------------------------------------------------------------------------
    #| Make an integration rule object according to method-spec and dimension.
    method make-rule(
            UInt:D :dim(:$dimension)!,
            :$method = Whatever,
            :$working-precision = Num
            --> Math::NIntegrate::Rule:D
                     ) {
        X::Math::NIntegrate::Internal.new(reason => 'INCORRECT_ARGUMENTS: the dimension for integration rules is expected to a positive integer.').throw
        unless $dimension > 0;

        # Not a rigorous check -- just to prevent developer mistakes.
        X::Math::NIntegrate::Internal.new(reason => 'INCORRECT_ARGUMENTS: the method argument is expected to be Map:D, Whatever, or WhateverCode.').throw
        unless $method.isa(Whatever) || $method.isa(WhateverCode) || $method ~~ Map:D;

        # A more rigorous rule check.
        with $method {
            X::Math::NIntegrate::Internal.new(reason => 'INCORRECT_ARGUMENTS: if $method is Map:D then is expected to have the keys "type", "name", and other options.').throw
            unless ($method.keys (&) <type name>).elems == 2;

            X::Math::NIntegrate::Internal.new(reason => 'INCORRECT_ARGUMENTS: if $method is Map:D its key "type" is expected to have the value "rule".').throw
            unless $method<type> eq 'rule';
        }

        # Default 1D rule
        my %default-spec = type => 'rule', name => 'GaussKronrodRule', points => 5;

        # Create rule by spec
        my $rule = do given $method {
            when $_.isa(Whatever) || $_.isa(WhateverCode) || $_ ~~ Map:D && $_<name>.isa(Whatever) {
                return $dimension == 1
                        ?? self.make-rule(method => %default-spec, :$dimension, :$working-precision)
                        !! self.make-rule(method => {type => 'rule', name => 'MultiDimensionalRule', generators => 9, :$dimension}, :$dimension, :$working-precision)
                        #!! self.make-rule(method => {type => 'rule', name => 'CartesianRule', method => %default-spec}, :$dimension, :$working-precision)
            }

            when $dimension > 1 &&
                    $_<name> ∈ <ClenshawCurtisRule GaussKronrodRule LobattoKronrodRule NewtonCotesRule TrapezoidalRule>  {
                self.make-rule(:$dimension, method => {name => 'CartesianRule', type => 'rule', :$method}, :$working-precision)
            }

            when $_<name> eq 'MultiDimensionalRule' {
                die 'MultiDimensionalRule works with dimensions heigher than 1.' unless $dimension > 1;
                Math::NIntegrate::Rule::MultiDimensional.new(generators => $_<generators> // $_<points> // 9, :$dimension, :$working-precision);
            }

            when $_<name> eq 'TrapezoidalRule' {
                my $romberg-quadrature = $method<romberg-quadrature> // $method<romberg> // True;
                Math::NIntegrate::Rule::Trapezoidal.new(points => $_<points> // 10, :$romberg-quadrature, :$working-precision);
            }

            when $_<name> eq 'TrapezoidalRuleSaturation' {
                my $romberg-quadrature = $method<romberg-quadrature> // $method<romberg> // True;
                Math::NIntegrate::Rule::TrapezoidalSaturation.new(points => $_<points> // 10, :$romberg-quadrature, :$working-precision);
            }

            when $_<name> eq 'ClenshawCurtisRule' {
                Math::NIntegrate::Rule::ClenshawCurtis.new(points => $_<points> // 5, :$working-precision);
            }

            when $_<name> eq 'GaussKronrodRule' {
                Math::NIntegrate::Rule::GaussKronrod.new(points => $_<gauss-points> // $_<points> // 5, :$working-precision);
            }

            when $_<name> eq 'LobattoKronrodRule' {
                Math::NIntegrate::Rule::LobattoKronrod.new(points => $_<lobatto-points> // $_<points> // 5, :$working-precision);
            }

            when $_<name> eq 'NewtonCotesRule' {
                Math::NIntegrate::Rule::NewtonCotes.new(points => $_<points> // 5, :$working-precision);
            }

            when $_<name> eq 'MonteCarloRule' {
                my $point-generator = $method<point-generator> // WhateverCode;
                Math::NIntegrate::Rule::MonteCarlo.new(points => $_<points> // 100, :$point-generator, :$dimension, :$working-precision);
            }

            when $_<name> eq 'DoubleExponentialRule' {
                Math::NIntegrate::Rule::DoubleExponential.new(:$dimension, :$working-precision);
            }

            when $_<name> eq 'CartesianRule' {
                my @components = do given $_<method> {
                    when Associative {
                        self.make-rule(:1dimension, method => $_, :$working-precision)
                    }
                    when Positional {
                        $_.map({ self.make-rule(:1dimension, method => $_, :$working-precision) })
                    }
                    default {
                        self.make-rule(:1dimension, method => %default-spec, :$working-precision)
                    }
                }
                Math::NIntegrate::Rule::Cartesian.new(:@components, :$dimension);
            }

            when $_<name> eq 'MultiPanelRule' {
                my $number-of-panels = $method<number-of-panels> // $method<panels> // $method<n> // WhateverCode;
                my @components = do given $_<method> {
                    when Associative {
                        self.make-rule(:1dimension, method => $_, :$working-precision)
                    }
                    when Positional {
                        $_.map({ self.make-rule(:1dimension, method => $_, :$working-precision) })
                    }
                    default {
                        self.make-rule(:1dimension, method => %default-spec, :$working-precision)
                    }
                }
                Math::NIntegrate::Rule::MultiPanel.new(:@components, :$number-of-panels);
            }

            # There should be more elegant check here
            when ::($_<name>.subst(/ <["']> /):g) !~~ Failure && ::($_<name>.subst(/ <["']> /):g) ~~ Math::NIntegrate::Rule::General {
                my $rule = ::($_<name>.subst(/ <["']> /):g).new(points => $_<points> // 5, :1dimension, :$working-precision);
                if $rule.dimension == 1 && $rule.dimension < $dimension {
                    $rule = Math::NIntegrate::Rule::Cartesian.new(components => [$rule,], :$dimension)
                }
                $rule
            }

            default {
                die "Unknown integration rule: $_<name>."
            }
        }

        return $rule
    }

    #------------------------------------------------------------------------------------
    #| Make an integration strategy object according to method-spec and dimension.
    method make-strategy(
            :$method = Whatever,
            :dim(:$dimension) is copy = Whatever,
            :$singularity-depth is copy = Whatever,
            :$singularity-handler is copy = Whatever,
            :$max-recursion is copy = Whatever,
            :$min-recursion is copy = Whatever,
            :$max-points is copy = Whatever,
            :$working-precision = Num,
            :$precision-goal = Whatever,
            :$accuracy-goal = Whatever,
            *%args
            --> Math::NIntegrate::Strategy:D
                         ) {

        # In the current design the strategy object is created before the regions.
        # Hence, only dimension is potentially needed for some of the strategies.
        # The most used strategies: GlobalAdaptive, LocalAdaptive, and AdaptiveMonteCarlo
        # do not need to know the dimensions of the integrand and ranges.

        X::Math::NIntegrate::Internal.new(reason => 'INCORRECT_ARGUMENTS: the dimension for integration strategies is expected to a positive integer.').throw
        unless $dimension > 0;

        # Not a rigorous check -- just prevent developer mistakes.
        X::Math::NIntegrate::Internal.new(reason => 'INCORRECT_ARGUMENTS: the method argument is expected to a Map:D, Whatever, or WhateverCode.').throw
        unless $method.isa(Whatever) || $method.isa(WhateverCode) || $method ~~ Map:D;

        # A more rigorous rule check.
        with $method {
            X::Math::NIntegrate::Internal.new(reason => 'INCORRECT_ARGUMENTS: if $method is Map:D then is expected to have the keys "type", "name", and other options.').throw
            unless ($method.keys (&) <type name>).elems == 2;

            X::Math::NIntegrate::Internal.new(reason => 'INCORRECT_ARGUMENTS: if $method is Map:D its key "type" is expected to have the value "strategy".').throw
            unless $method<type> eq 'strategy';
        }

        # Reassign options
        $max-points = $method<max-points> // $max-points // Whatever;
        $max-recursion = $method<max-recursion> // $max-recursion // 12;
        $min-recursion = $method<min-recursion> // $min-recursion // 0;
        $singularity-depth = $method<singularity-depth> // $singularity-depth // ($dimension == 1 ?? 4 !! Inf);
        $singularity-handler = $method<singularity-handler> // $singularity-handler // 'imt';

        # Default strategy
        my %default-spec = type => 'strategy', name => 'GlobalAdaptive', method => Whatever;

        # Create strategy by spec
        my $strategy = do given $method {
            when $_.isa(Whatever) || $_.isa(WhateverCode) {
                return self.make-strategy(
                        method => %default-spec,
                        :$dimension,
                        :$singularity-depth,
                        :$singularity-handler,
                        :$max-points,
                        :$max-recursion,
                        :$min-recursion,
                        :$precision-goal,
                        :$accuracy-goal,
                        |%args
                        )
            }

            when $_<name> eq 'GlobalAdaptive' {
                Math::NIntegrate::Strategy::GlobalAdaptive.new(
                        :$min-recursion,
                        :$max-recursion,
                        :$singularity-depth,
                        :$singularity-handler,
                        :$max-points
                        );
            }

            when $_<name> eq 'LocalAdaptive' {
                # Specific local adaptive options
                my $partitioning = $method<partitioning> // Whatever;
                my $initial-estimate-relaxation = $method<initial-estimate-relaxation> // True;

                Math::NIntegrate::Strategy::LocalAdaptive.new(
                        :$min-recursion,
                        :$max-recursion,
                        :$singularity-depth,
                        :$singularity-handler,
                        :$max-points,
                        :$partitioning,
                        :$initial-estimate-relaxation
                        );
            }

            when $_<name> eq 'AdaptiveMonteCarlo' {
                # Specific adaptive monte carlo options
                my $bisection-dithering = $method<bisection-dithering> // 0;
                my $partitioning = $method<partitioning> // Whatever;
                my $random-seed = $method<random-seed> // Whatever;
                $max-points = 50_000 without $max-points;

                Math::NIntegrate::Strategy::AdaptiveMonteCarlo.new(
                        :$min-recursion,
                        :$max-recursion,
                        :$max-points,
                        :$bisection-dithering
                        :$partitioning,
                        :$random-seed
                        );
            }

            when $_<name> eq 'AdaptiveQuasiMonteCarlo' {
                # Specific adaptive monte carlo options
                my $bisection-dithering = $method<bisection-dithering> // 0;
                my $partitioning = $method<partitioning> // Whatever;
                my $random-seed = $method<random-seed> // Whatever;
                $max-points = 50_000 without $max-points;

                Math::NIntegrate::Strategy::AdaptiveQuasiMonteCarlo.new(
                        :$min-recursion,
                        :$max-recursion,
                        :$max-points,
                        :$bisection-dithering
                        :$partitioning,
                        :$random-seed
                        );
            }

            when $_<name> eq 'MonteCarlo' {
                # Specific monte carlo options
                my $partitioning = $method<partitioning> // Whatever;
                my $random-seed = $method<random-seed> // Whatever;
                $max-points = 50_000 without $max-points;

                Math::NIntegrate::Strategy::MonteCarlo.new(
                        :$min-recursion,
                        :$max-recursion,
                        :$max-points,
                        :$partitioning,
                        :$random-seed
                        );
            }

            when $_<name> eq 'QuasiMonteCarlo' {
                # Specific quasi monte carlo options.
                my $partitioning = $method<partitioning> // Whatever;
                my $random-seed = $method<random-seed> // Whatever;
                $max-points = 50_000 without $max-points;

                Math::NIntegrate::Strategy::QuasiMonteCarlo.new(
                        :$min-recursion,
                        :$max-recursion,
                        :$max-points,
                        :$partitioning,
                        :$random-seed
                        );
            }

            when $_<name> eq 'DoubleExponential' {
                # DoubleExponential must have a DoubleExponentialRule as rule.
                # See the verification check and assigment before calling method make-rule in method make-integrator.

                Math::NIntegrate::Strategy::DoubleExponential.new(
                        :$min-recursion,
                        :$max-recursion,
                        :$max-points,
                        );
            }

            when $_<name> eq 'Trapezoidal' {
                # Trapezoidal must have a TrapezoidalRule as rule.
                # See the verification check and assigment before calling method make-rule in method make-integrator.

                Math::NIntegrate::Strategy::Trapezoidal.new(
                        :$min-recursion,
                        :$max-recursion,
                        :$max-points,
                        );
            }

            # There should be more elegant check here
            when ::($_<name>.subst(/ <["']> /):g) !~~ Failure && ::($_<name>.subst(/ <["']> /):g) ~~ Math::NIntegrate::Strategy {
                # This does not handle additional options
                ::($_<name>.subst(/ <["']> /):g).new(
                        :$min-recursion,
                        :$max-recursion,
                        :$singularity-depth,
                        :$singularity-handler,
                        :$max-points,
                        )
            }

            default {
                die "Unknown integration strategy: $_<name>."
            }
        }

        return $strategy
    }

    #------------------------------------------------------
    #| Make an integration strategy decorator object according to method-spec and (leaf) strategy.
    method make-strategy-decorator(
            :$method = Whatever,
            Math::NIntegrate::Strategy:D :$strategy) {

        return $strategy if $method.isa(Whatever);

        # Create strategy decorator by spec
        my $decorated = do given $method {
            when $_<name> eq 'UnitCubeRescaling' {
                self.rescale-to-unit-cubes(Math::NIntegrate::Strategy::UnitCubeRescaling.new(component => $strategy))
            }

            default {
                die "Unknown integration strategy: $_<name>."
            }
        }

        return $decorated
    }

    #------------------------------------------------------
    #| Full integrator creation
    method make-integrator(
            Math::NIntegrate::NumericalFunction :$integrand!,
            :%ranges!,
            :$method = Whatever,
            :$working-precision = Num,
            *%args
            --> Math::NIntegrate::Strategy:D
                         ) {

        # The method option is parsed and validated at this point.

        # Default strategy options
        my %default = min-recursion => 4, max-recursion => 12, singularity-depth => Whatever, singularity-handler => 'imt';

        # Bounds
        # Ranges are already normalized at this point.
        my %bounds = min => [], max => [];
        %ranges.sort(*.value<index>).map({
            %bounds<min>.push($_.value<min>);
            %bounds<max>.push($_.value<max>)
        });

        # Integration rule
        # At this point $method is normalized with :full-spec

        # We have to assign proper default rule of Monte-Carlo strategies.
        # Should this check-&-assigment be done in the:
        # (i) Interpreter/actions class, ::Processing::Grammar::MethodSpec, or
        # (ii) method make-rule ?
        # This seems to be more of an AbstractFactory type of processing. (Hence, option (i).)
        my $rule-spec = $method<method><method> // Whatever;
        if ($rule-spec.isa(Whatever) || $rule-spec<name>.isa(Whatever)) {
            if $method<method><name>.contains('QuasiMonteCarlo') {
                $rule-spec = %(name => 'MonteCarloRule', point-generator => 'hammersley', type => 'rule')
            } elsif $method<method><name>.contains('MonteCarlo') {
                $rule-spec = %(name => 'MonteCarloRule', type => 'rule')
            }
        }

        # Make sure QuasiMonteCarlo has a low-discrepancy point generator
        if $method<method><name>.contains('QuasiMonteCarlo') && $rule-spec ~~ Map:D {
            if $rule-spec<name> eq 'MonteCarloRule' {
                $rule-spec<point-generator> = $rule-spec<point-generator> // 'hammersley'
            }
        }

        # Trapezoidal strategy delegation and rule
        if $method<method><name> eq 'Trapezoidal' {
            if %bounds<min>>>.abs.any ~~ Inf || %bounds<max>>>.abs.any ~~ Inf {
                # For infinite or semi-infinite ranges Trapezoidal becomes DoubleExponential
                $method<method><name> = 'DoubleExponential'
            } else {
                # Trapezoidal strategy must have TrapezoidalRule as a rule
                $rule-spec = %(name => 'TrapezoidalRuleSaturation', type => 'rule')
            }
        }

        # DoubleExponential strategy must have DoubleExponentialRule as a rule
        $rule-spec = %(name => 'DoubleExponentialRule', type => 'rule')
        if $method<method><name> eq 'DoubleExponential';

        my $rule = self.make-rule(
                method => $rule-spec,
                dimension => %bounds<min>.elems,
                :$working-precision);

        # Derive the region ranges
        # Multiple ranges are expected for specs like <x 0 1 3>, <y 1 3 5 7>
        my @region-ranges = |self.make-region-ranges(%ranges);

        # Make regions
        # The numerical function object for the integrand is already made
        # This is over the whole region, but we have to respect user-specified inner range points (see the next line)
        #my @regions = self.make-region($integrand, %bounds<min>, %bounds<max>, :$rule);
        my @regions = @region-ranges.map({ self.make-region($integrand, $_.head, $_.tail, :$rule) });

        # In the future:
        # - More than one region is obtained from the original ranges
        # - The integration rule object is set to all regions

        # Make the strategy
        $!strategy = self.make-strategy(
                method => $method<method> // Whatever,
                dimension => %ranges.elems,
                |%args);

        # Attach regions to strategies
        $!strategy.regions = |@regions;

        # Make the decorator
        die 'INCORRECT_ARGUMENTS: the method option is expected to hae a strategy decorator.'
        unless $method<type> eq 'decorator';

        if $method<name> ne 'None' {
            # Make the strategy decorator
            $!strategy = self.make-strategy-decorator(:$method, :$!strategy);
        }

        return $!strategy
    }
}
