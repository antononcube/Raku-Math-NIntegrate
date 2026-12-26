# Error handling policies

Looking at [`NumericalFunction.rakumod`](../../lib/Math/NIntegrate/NumericalFunction.rakumod), I would recommend adopting **different error-handling policies for numerical evaluation failures, integration failures, and internal programming errors**.

In particular, an unsuccessful evaluation of an integrand is not necessarily an error of the numerical integration algorithm. It can constitute useful information for that algorithm.

## **1. Suggested error taxonomy**

I would slightly expand your three categories into five:

| Error category                | Example                                              | Suggested treatment                                 |
| ----------------------------- | ---------------------------------------------------- | --------------------------------------------------- |
| Numerical evaluation          | Division by zero at a sampling point                 | Local recovery or resampling                        |
| Invalid numerical result      | `NaN`, `Inf`, `-Inf`, non-numeric value              | Classify and report to the integration rule         |
| Integration algorithm failure | Failure to converge or exhausted recursion           | Return a structured failure or unconverged estimate |
| Incorrect user arguments      | Invalid integration interval or method specification | `fail` with a custom exception                      |
| Internal programming failure  | Unimplemented functionality, violated invariants     | `die` or `.throw`                                   |

The crucial distinction is between:

- **Mathematical difficulties** — expected during numerical computations.
- **Algorithmic difficulties** — meaningful outcomes of numerical computations.
- **Programming difficulties** — defects in the implementation.

These should not necessarily be represented or intercepted in the same way.

## **2. Problems with the current&#x20;**`NumericalFunction.eval`

In the linked implementation, the integrand is evaluated inside `try`. When an exception occurs, a second evaluation may be attempted at a perturbed point; unsuccessful evaluations produce a warning and return `Whatever`. Nonfinite results are handled separately.&#x20;

[image](https://www.google.com/s2/favicons?domain=https://github.com\&sz=32)

GitHub



I see several architectural issues:

| Current behavior                                      | Potential problem                                                                 |
| ----------------------------------------------------- | --------------------------------------------------------------------------------- |
| Unqualified `try`                                     | Mathematical errors and programming errors inside the integrand are treated alike |
| Returning `Whatever`                                  | Original exception and associated diagnostic information are lost                 |
| Retrying after any exception                          | Perturbing arguments cannot fix many programming errors                           |
| Assigning directly to `$!value`                       | A failed evaluation may leave a previously computed value in the object           |
| Returning nonfinite values                            | They can contaminate quadrature estimates and error estimates                     |
| Warning at the evaluation level                       | Adaptive algorithms can generate excessive diagnostics                            |
| Checking derivative-sign arguments only after failure | Invalid arguments might remain undetected until an exceptional evaluation occurs  |

There is also a smaller issue: the suppression message guarded by `$!nan-count ≥ 3` can itself be emitted repeatedly, rather than just once.

## **3. Proposed error-handling architecture**

I would place error-handling boundaries at three different levels.

### **Public API — NIntegrate**

Argument validation, public error protocol, diagnostic reporting

CATCH → fail

### **Integration strategy**

Convergence, subdivision, recursion limits, strategy selection

Algorithmic recovery

### **Integration rule**

Quadrature estimates, weights, sampling-point validity

Sample recovery

### **NumericalFunction**

Evaluation and classification of numerical results

Selective CATCH

### **User-provided integrand**

Arbitrary callable supplied by the package consumer

**Internal programming exceptions**

Propagate through all layers without numerical recovery.

The integration rule and integration strategy are conceptually better positioned to decide what to do with unsuccessful sampling points than `NumericalFunction` alone.

## **4. Custom exception hierarchy**

I would introduce an `Exceptions.rakumod` module with an exception hierarchy along these lines:

```mermaid
graph TD
    E["Exception"] --> N["X::Math::NIntegrate"]
    N --> P["Problem"]
    N --> I["Internal"]
    P --> A["InvalidArguments"]
    P --> V["Evaluation"]
    P --> C["Convergence"]
    V --> S["Singularity"]
    V --> F["NonFinite"]
    V --> T["NonNumeric"]
    I --> U["NotImplemented"]
    I --> B["InvariantViolation"]
```


The main purpose is **selective exception interception**.

For example:

```raku
class X::Math::NIntegrate is Exception {
    has Str $.reason;

    method message() { $!reason }
}

class X::Math::NIntegrate::Problem
    is X::Math::NIntegrate { }

class X::Math::NIntegrate::Internal
    is X::Math::NIntegrate { }

class X::Math::NIntegrate::Convergence
    is X::Math::NIntegrate::Problem { }

class X::Math::NIntegrate::NotImplemented
    is X::Math::NIntegrate::Internal { }
```

Instead of:

```raku
fail "INTERNAL_ERROR: Method not implemented";
```

use:

```raku
X::Math::NIntegrate::NotImplemented.new(
    reason => "Method not implemented"
).throw;
```

This eliminates the need to encode the error category in a string prefix and allows for different handling policies.

## **5. Selective handling in&#x20;**`NumericalFunction.eval`

Rather than intercepting every exception indiscriminately, I would initially handle only explicitly recognized nuclear numerical exceptions, such as `X::Numeric::DivideByZero`.

For example:

```raku
{
    use fatal;

    CATCH {
        when X::Numeric::DivideByZero {
            # Record unsuccessful numerical evaluation
        }

        default {
            .rethrow;
        }
    }

    $value = &!function(|@args);
}
```

An unknown method, incorrect signature, invalid attribute access, or internal exception should not automatically trigger a perturbed numerical evaluation.

### **An important Raku-specific complication**

The following expressions do not necessarily produce the same kind of error:

```raku
1 / 0
1 div 0
1e0 / 0e0
0e0 / 0e0
```

Raku supports zero-denominator rational values and IEEE floating-point special values. An exception may be deferred until certain operations are performed on a rational result.&#x20;

[image](https://www.google.com/s2/favicons?domain=https://docs.raku.org\&sz=32)

Raku Documentation+1



Consequently, `try` alone is insufficient for determining whether an integrand evaluation has been successful.

An explicit result-classification step is needed.

## **6. Replace&#x20;**`Whatever`**&#x20;with a structured numerical evaluation outcome**

I see two reasonable design alternatives.

| Approach                                   | Advantages                                                    | Disadvantages                                       |
| ------------------------------------------ | ------------------------------------------------------------- | --------------------------------------------------- |
| Return `Failure`                           | Native Raku mechanism; minimal new infrastructure             | Accidental escalation and destruction-time warnings |
| Return a dedicated evaluation-issue object | Explicit semantics; rich diagnostics; no accidental exception | Requires changes to consuming algorithms            |

I prefer the second approach for recoverable sampling failures.

For example:

```raku
class SampleIssue {
    has @.point;
    has Str $.reason;
    has Exception $.cause;
}
```

An evaluation routine can return either a number or a `SampleIssue`.

```raku
my $res = $numerical-function.eval(@point);

given $res {
    when SampleIssue {
        # Attempt numerical recovery
    }

    when Numeric:D {
        # Use in the quadrature calculation
    }

    default {
        die "Unexpected evaluation result";
    }
}
```

The distinction from `Failure` is important: a `SampleIssue` is not an unhandled exception. It is an ordinary object representing an unsuccessful numerical sample.

### **A possible evaluation helper**

Assuming real-valued integrands:

```raku
method !evaluate-once(@point) {
    my $value;
    my $issue;

    {
        use fatal;

        CATCH {
            when X::Numeric::DivideByZero {
                $issue = SampleIssue.new(
                    point  => @point.Array,
                    reason => "DivisionByZero",
                    cause  => $_
                );
            }

            default {
                .rethrow;
            }
        }

        $value = &!function(|@point);

        if $value ~~ Failure:D {
            $value.self;
            $value.exception.throw;
        }
    }

    return $issue if $issue.defined;

    return SampleIssue.new(
        point  => @point.Array,
        reason => "NonNumeric"
    ) unless $value ~~ Real:D;

    return SampleIssue.new(
        point  => @point.Array,
        reason => "ZeroDenominator"
    ) if $value ~~ Rational && $value.denominator == 0;

    return SampleIssue.new(
        point  => @point.Array,
        reason => "NonFinite"
    ) if $value ~~ Num && (
        $value.isNaN || $value == Inf || $value == -Inf
    );

    return $value;
}
```

The explicit `Failure` check also accounts for integrands that construct `Failure` objects directly. `.self` throws an unhandled failure's associated exception; the subsequent `.throw` covers an already-handled failure.&#x20;

[image](https://www.google.com/s2/favicons?domain=https://docs.raku.org\&sz=32)

Raku Documentation



For performance, no additional result object is created on the successful numerical evaluation path.

## **7. Separate evaluation from numerical recovery**

Your existing perturbation mechanism is useful, especially with the IMT and infinite-range transformations. However, I would treat perturbation as a recovery policy, not as an intrinsic part of exception handling.

```mermaid
flowchart TD
    A[Evaluate integrand] --> B{Valid<br>numerical<br>result?}

    B -->|Yes| C[Accept sample]
    B -->|No| D{Permitted recovery?}

    D -->|Yes| E[Perturb or subdivide<br/>with retry limit]
    D -->|No| F[Propagate issue<br/>to integration rule]

    E -.-> A

    classDef success fill:#dcfce7,stroke:#16a34a,color:#166534
    classDef decision fill:#fef3c7,stroke:#d97706,color:#92400e
    classDef recovery fill:#dbeafe,stroke:#2563eb,color:#1e40af
    classDef failure fill:#fee2e2,stroke:#dc2626,color:#991b1b

    class C success
    class B,D decision
    class E recovery
    class F failure
```

For example:

- Perturbation may be appropriate at a known transformed endpoint.
- Subdivision may be appropriate for an interior singularity.
- An alternative integration rule may avoid problematic sampling points.
- A non-numeric result generally warrants termination.
- An unexpected programming exception should propagate.

### **Numerical considerations**

Simply replacing \\(f(x)\\) with \\(f(x+\epsilon)\\) is not always mathematically justified.

Consider these three integrands:

\\[ \frac{\sin x}{x} \\]

**Removable singularity**

A nearby value may approximate the limit.

\\[ \frac{1}{\sqrt{x}} \\]

**Integrable singularity**

Prefer a suitable transformation or quadrature rule.

\\[ \frac{1}{x^2} \\]

**Non-integrable singularity**

Finite nearby samples do not establish convergence.

I would also make the perturbation:

- Dependent on working precision.
- Dependent on coordinate scale.
- Constrained to the integration region.
- Verified to produce a representably different point.
- Recorded as a perturbed evaluation.

The distinction between the requested evaluation point and the actual evaluation point is particularly relevant to your existing `last-argument-values` attribute.

## **8. Use&#x20;**`CATCH`**&#x20;at the public integration boundary**

This is where I would use the idiom discussed earlier, but selectively rather than universally.

Instead of:

```raku
my $res = try {
    # Numerical integration
};

fail $! if $!;

$res
```

consider:

```raku
my $res;
my $problem;

{
    use fatal;

    CATCH {
        when X::Math::NIntegrate::Problem {
            $problem = $_;
        }

        default {
            .rethrow;
        }
    }

    $res = perform-integration();
}

fail $problem if $problem.defined;

$res
```

This gives the desired distinction:

| Exception                          | Public API behavior                        |
| ---------------------------------- | ------------------------------------------ |
| Invalid arguments                  | `Failure`                                  |
| Unrecoverable integrand evaluation | `Failure`                                  |
| Convergence failure                | `Failure` or structured unconverged result |
| Not implemented                    | Thrown exception                           |
| Internal invariant violation       | Thrown exception                           |
| Unknown programming error          | Thrown exception                           |

The consumer still has the option of using `try`, `CATCH`, or `use fatal` at a higher level.

## **9. Separate diagnostics from exceptions**

Given that adaptive integration can involve thousands or millions of function evaluations, I would minimize the use of `warn` inside `NumericalFunction`.

Instead, maintain evaluation diagnostics such as:

```raku
has UInt $.evaluation-count;
has UInt $.failed-evaluation-count;
has UInt $.non-finite-count;
has UInt $.perturbed-evaluation-count;
has @.failed-evaluation-points;
```

The integration strategy or public API can then produce a consolidated diagnostic:

```plaintext
Math::NIntegrate:
    Evaluations:            14287
    Unsuccessful samples:      12
    Recovered samples:          9
    Unrecovered samples:        3
    Non-finite results:         4
    Convergence:            False
```

The existing `$.monitor` attribute might also be utilized for delivering these diagnostic events.

For large computations, I would retain counters and only a bounded number of problematic evaluation points.

This is similar to the distinction in Wolfram Language between computational results, messages, and evaluation monitoring.

## **10. Recommended regression tests**

I would add a dedicated test file, for example `t/Errors-and-failures.rakutest`.

| Integrand or condition                    | Expected behavior                                                |
| ----------------------------------------- | ---------------------------------------------------------------- |
| `-> $x { $x² }`                           | Normal evaluation                                                |
| `-> $x { 0 }`                             | Zero accepted as valid                                           |
| `-> $x { 1 div $x }` at zero              | Numerical exception classified                                   |
| `-> $x { 1 / $x }` at zero                | Zero-denominator result classified                               |
| `-> $x { Inf }`                           | Nonfinite result classified                                      |
| `-> $x { NaN }`                           | Nonfinite result classified                                      |
| `-> $x { "abc" }`                         | Non-numeric result classified                                    |
| `-> $x { Nil }`                           | Undefined result classified                                      |
| `-> $x { fail "Error" }`                  | Exception propagated unless explicitly classified as recoverable |
| `-> $x { die "Error" }`                   | Unexpected exception propagated                                  |
| Successful evaluation followed by failure | No stale numerical value                                         |
| Unsupported integration method            | Typed exception                                                  |
| Exhausted recursion or evaluation budget  | Algorithmic failure                                              |
| Invalid derivative-sign specification     | Argument-validation failure                                      |

Additionally, tests should verify the absence of `"WARNING: unhandled Failure detected in DESTROY"`.

## **11. Overall recommendation**

I would adopt this package-wide policy:

Evaluations

**Return numbers or structured sample issues.**

Recoverable numerical difficulties are represented as data.

Algorithms

**Recover, subdivide, retry, or report non-convergence.**

Decisions are made by integration rules and strategies.

Public API

**Return&#x20;**`Failure`**&#x20;for anticipated, unrecoverable integration problems.**

The consumer controls their ultimate handling.

Internal

**Throw typed exceptions.**

Programming defects must not be disguised as numerical difficulties.

In other words, I would **not** use `fail $! if $!` indiscriminately throughout `Math::NIntegrate`. I would use it selectively at abstraction boundaries.

The most important architectural improvement would be to distinguish **unsuccessful numerical evaluation as part of normal numerical computation** from **exceptional control flow caused by programming defects**.

*Scope of review:* I inspected the linked revision of `NumericalFunction.rakumod`. The other repository files were not accessible, so the proposed integration-rule and strategy changes are architectural suggestions rather than a verified package-wide refactoring. The code sketches have not been executed.