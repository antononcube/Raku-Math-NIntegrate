use v6.d;

use Math::NIntegrate::Utilities;
use Math::NIntegrate::Rule::General;
use JSON::Fast;

class Math::NIntegrate::Rule::LobattoKronrod
        is Math::NIntegrate::Rule::General {
    has $.points;
    has %.rule-data;

    submethod BUILD(UInt:D :$!points, :$working-precision = Num) {
        my %res = self.make-weights($!points, $working-precision);
        self.abscissas = |%res<abscissas>;
        self.weights = |%res<weights>;
        self.error-weights = |%res<error-weights>;
    }

    multi method new($points, $working-precision = Num) {
        self.bless(:$points, :$working-precision)
    }

    multi method new(:$points, :prec(:$working-precision) = Num) {
        self.bless(:$points, :$working-precision)
    }

    method make-weights(UInt:D $points, $working-precision = Num) {
        die 'The first argument is expected to be a positive integer between 3 and 20.' unless 3 ≤ $points ≤ 20;

        if %!rule-data.elems == 0 {
            %!rule-data = from-json(slurp(%?RESOURCES<lobatto-kronrod-rules.json>));
        }

        return %!rule-data{$points.Str};
    }
}
