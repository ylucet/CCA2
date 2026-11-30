classdef algBranchTest < matlab.unittest.TestCase
% Unit tests for algBranch, the evaluator of ONE BRANCH of an implicit algebraic face.
%
% BUCKET: fast (a quartic root-find per point; no symbolic call anywhere).
%
% THE ORACLE IS A CLOSED FORM IN EVERY CASE. Each fixture is a polynomial whose branches are known
% by hand, so agreement is evidence about this routine and not about a shared expression. The last
% fixture is the real one: the bridge face DECISIONS.md 2026-09-05 derived and checked against the
% primal definition of the envelope, written implicitly as Alg.m records it.

    methods (Test)

        function theVECTORISEDPathAgreesWithThePointwiseOne(t)
        % 2026-11-01: a fibre of degree <= 2 in z is solved on all points at once (one output);
        % asking for info takes the pointwise loop. Random quadratic and linear fibres, plus points
        % ON a discriminant curve (double roots) and fibres whose leader vanishes on a line.
            rng(1101);
            for trial = 1:60
                P = randi([-9 9], 3, 3, 3);
                if mod(trial, 5) == 0, P(:,:,3) = 0; end                 % linear in z
                if mod(trial, 7) == 0, P(:,:,3) = 0;  P(2,1,3) = 1; end  % leader x: zero on x = 0
                X = randn(200, 2) * 3;
                X(1:20, 1) = 0;
                % the fibre z^2 - (x - y)^2 ... double root on x = y
                for b = [1 2 -1 -2]
                    z1 = algBranch(P, X, b);
                    [z2, ~] = algBranch(P, X, b);
                    t.verifyEqual(isnan(z1), isnan(z2), sprintf('trial %d branch %d: which points have it', trial, b));
                    k = ~isnan(z1);
                    t.verifyEqual(z1(k), z2(k), 'RelTol', 1e-9, 'AbsTol', 1e-9, sprintf('trial %d branch %d', trial, b));
                end
            end
            P = zeros(3,3,3);  P(1,1,3) = 1;  P(3,1,1) = -1;  P(2,2,1) = 2;  P(1,3,1) = -1;   % z^2 - (x-y)^2
            X = [linspace(-2, 2, 50).', linspace(-2, 2, 50).' + [zeros(25,1); 1e-9 * ones(25,1)]];
            for b = [1 -1]
                z1 = algBranch(P, X, b);  [z2, ~] = algBranch(P, X, b);
                t.verifyEqual(z1, z2, 'AbsTol', 1e-9);
            end
        end

        function aSMALLLeadingCoefficientIsKeptWhenItIsNotZero(testCase)
        % z^2 - 2^50: top root 2^25. The leading coefficient is 2^-50 of the largest, and the old
        % "relative to the largest coefficient" drop treated it as zero and lost the root (found
        % 2026-10-11 on erratum Example 2, where a quartic fibre's leader 16 sits against 1.6e17
        % and came back as a cubic with the wrong top root). Zero means within the coefficient's
        % OWN rounding error, not small next to another coefficient.
            P = zeros(1, 1, 3);  P(1,1,1) = -2^50;  P(1,1,3) = 1;
            testCase.verifyEqual(algBranch(P, [0 0; 3 -1], -1), [2^25; 2^25], 'RelTol', 1e-12);
            testCase.verifyEqual(algBranch(P, [0 0], 1), -2^25, 'RelTol', 1e-12);
        end

        function theTwoBranchesOfACONEAreTheTwoSIGNSOfANorm(testCase)
        % p = z^2 - (x^2 + y^2), whose branches are -|x| and +|x| -- the shape every bridge face
        % has (affine plus a norm), with the affine part zero. Branch 1 is the LOWER root and
        % branch 2 the upper, which is the ascending convention algBranch documents.
            P = zeros(3,3,3);
            P(1,1,3) =  1;      % z^2
            P(3,1,1) = -1;      % -x^2
            P(1,3,1) = -1;      % -y^2
            X = [3 4; 1 0; 0 1; -5 12; 0.5 0.5; -2 -2];
            r = sqrt(sum(X.^2, 2));
            testCase.verifyEqual(algBranch(P, X, 1), -r, 'AbsTol', 1e-12, 'lower branch');
            testCase.verifyEqual(algBranch(P, X, 2),  r, 'AbsTol', 1e-12, 'upper branch');
        end

        function aBRANCHTHATDOESNOTEXISTThereIsNaNAndNotAWrongNumber(testCase)
        % p = z^2 - (x - 2) has NO real root where x < 2, and exactly one (a double) at x = 2. The
        % answer there is "this face does not reach this point", and the one thing it must never be
        % is a plausible number. A third branch never exists at all.
            P = zeros(2,1,3);
            P(1,1,3) =  1;      % z^2
            P(2,1,1) = -1;      % -x
            P(1,1,1) =  2;      % +2
            X = [1 0; 0 0; -5 0; 3 0; 6 0];
            z1 = algBranch(P, X, 1);
            testCase.verifyTrue(all(isnan(z1(1:3))), 'no real root where x < 2');
            testCase.verifyEqual(z1(4:5), [-1; -2], 'AbsTol', 1e-12, 'lower branch where it exists');
            testCase.verifyEqual(algBranch(P, X, 2), [NaN;NaN;NaN;1;2], 'AbsTol', 1e-12);
            testCase.verifyTrue(all(isnan(algBranch(P, X, 3))), 'there is no third branch');
        end

        function theBRANCHCOUNTIsReportedWITHMULTIPLICITY(testCase)
        % The second output exists for the producer, not the reader: a face is only well-formed
        % where the number of real roots is constant, so the assembly has to be able to SEE the
        % count rather than infer it from a value that came back NaN.
        %
        % WITH MULTIPLICITY, and that is a decision rather than an accident. At x = 0 the two
        % branches of z^2 = x MEET, and `roots` returns the double root as two entries. Collapsing
        % them to one would need a tolerance -- `roots` separates a true double root by about
        % sqrt(eps), never exactly -- and that tolerance would be deciding a STRUCTURAL question
        % (do two branches merge here), which is the one kind of question this project never lets a
        % tolerance answer. So the count is the multiset's, branches 1 and 2 agree at the merge, and
        % the merge locus is the discriminant curve, which a well-formed face has on its BOUNDARY.
            P = zeros(2,1,3);
            P(1,1,3) = 1;  P(2,1,1) = -1;          % z^2 - x
            [~, info] = algBranch(P, [-1 0; 0 0; 4 0; 9 0], 1);
            testCase.verifyEqual(info.nreal, [0; 2; 2; 2], 'multiplicity counted');
            testCase.verifyEqual(info.allReal{4}, [-3; 3], 'AbsTol', 1e-12, 'sorted ascending');
            % the two branches AGREE at the merge, which is what makes the index continuous there
            X0 = [0 0];
            testCase.verifyEqual(algBranch(P, X0, 1), algBranch(P, X0, 2), 'AbsTol', 1e-7);
        end

        function aDOUBLERootThatRootsReturnsAsAComplexPairIsStillReal(testCase)
        % Where the two branches MEET the fibre is a perfect square, and `roots` can return that
        % double root as a complex pair with imaginary part ~ sqrt(eps) -- (z + 0.75)^2 comes back
        % as -0.75 +- 9.3e-9 i, past imagTol = 1e-10, so the point had NO branch. Measured on the
        % c = -2 AlgCrv (2026-09-25): the bridge's two branches meet on the domain edge x = 0, and
        % f** evaluated to +Inf at (0, 0.5) and (0, 0.7), points of dom f. The contract is the one
        % theBRANCHCOUNTIsReportedWITHMULTIPLICITY pins: at the merge, two equal real branches.
            for r = [0.75 0.91 1/3]
                P = zeros(1,1,3);
                P(1,1,3) = 1;  P(1,1,2) = 2*r;  P(1,1,1) = r^2;      % (z + r)^2
                testCase.verifyEqual(algBranch(P, [0 0.5], 1), -r, 'AbsTol', 1e-7, 'branch 1');
                testCase.verifyEqual(algBranch(P, [0 0.5], 2), -r, 'AbsTol', 1e-7, 'branch 2');
                [~, info] = algBranch(P, [0 0.5], 1);
                testCase.verifyEqual(info.nreal, 2, 'a double root counts twice');
            end
        end

        function aNEARDoubleRootIsNOTCollapsedToTheMean(testCase)
        % (z - 1)^2 = x: at x = 1e-12 the branches are 1 +- 1e-6, distinct, but the discriminant 4x
        % is within the double-root test's 1e-12 of its terms (~8), and the mean 1 came back for
        % both -- 1e-6 off. On the poly2 kink (2026-10-30) the same collapse, 6.6e-6 off near the
        % bridge's merge curve, made the bridge face lose a point it owns (exact: slack +1.1e-6)
        % and kinkSubdivisionTest read a hole. Only a NEGATIVE computed discriminant is the double root.
            P = zeros(2,1,3);
            P(1,1,3) = 1;  P(1,1,2) = -2;  P(1,1,1) = 1;  P(2,1,1) = -1;   % z^2 - 2z + 1 - x
            for x = [1e-12 3e-13 1e-14]
                testCase.verifyEqual(algBranch(P, [x 0], -1), 1 + sqrt(x), 'AbsTol', 1e-9, sprintf('upper, x = %g', x));
                testCase.verifyEqual(algBranch(P, [x 0], 1), 1 - sqrt(x), 'AbsTol', 1e-9, sprintf('lower, x = %g', x));
            end
        end

        function CROSSINGBranchesAreSplitEXACTLYInsideTheRoundingWindow(testCase)
        % z^2 = (x + y - 1)^2: the branches +-(x + y - 1) CROSS on the line x + y = 1, and at distance
        % 1e-8 from it D = 4e-16 is within rounding of its terms (~16), so the doubles returned the
        % mean 0 for both. On the 3-convex-edge triangle that put a face's branch ~1e-7 off within
        % 3e-7 of the hypotenuse, and points there fell out of every face (2026-11-03). D is exact
        % in BigDecimal at a double point: here > 0, so the branches split -- for both paths.
            P = zeros(3,3,3);
            P(1,1,3) = 1;                                              % z^2
            P(3,1,1) = -1;  P(2,2,1) = -2;  P(1,3,1) = -1;             % - (x + y - 1)^2
            P(2,1,1) = 2;   P(1,2,1) = 2;   P(1,1,1) = -1;
            for d = [1e-8 1e-10 1e-13]
                X = [0.5, 0.5 - d];  s = abs((X(1) - 0.5) + (X(2) - 0.5));   % exact (Sterbenz)
                testCase.verifyEqual(algBranch(P, X, -1), s, 'RelTol', 1e-12, sprintf('upper, d = %g', d));
                testCase.verifyEqual(algBranch(P, X, 1), -s, 'RelTol', 1e-12, sprintf('lower, d = %g', d));
                [z, info] = algBranch(P, X, -1);                       % the pointwise path
                testCase.verifyEqual(z, s, 'RelTol', 1e-12, sprintf('pointwise upper, d = %g', d));
                testCase.verifyEqual(info.nreal, 2);
            end
            testCase.verifyEqual(algBranch(P, [0.5 0.5], -1), 0, 'ON the line: the double root');
        end

        function aTRUEDoubleRootIsNotSPLITByRounding(testCase)
        % (z - (x + y))^2: D = 0 exactly, computed as a rounding-size number of either sign. Split
        % by the formula, the branches sit ~sqrt(eps) apart -- erratum Example 1's edge y = 2x
        % came out 2e-8 high that way (2026-10-30). Within rounding it is the double root.
            P = zeros(3,3,3);
            P(1,1,3) = 1;  P(2,1,2) = -2;  P(1,2,2) = -2;              % z^2 - 2(x+y) z
            P(3,1,1) = 1;  P(2,2,1) = 2;  P(1,3,1) = 1;                % + (x+y)^2
            rng(11);  X = rand(200, 2) * 3 - 1;
            testCase.verifyEqual(algBranch(P, X, -1), sum(X,2), 'AbsTol', 1e-12, 'upper');
            testCase.verifyEqual(algBranch(P, X, 1), sum(X,2), 'AbsTol', 1e-12, 'lower');
        end

        function aQUARTICBranchIsSelectedByIndexAndNotByMagnitude(testCase)
        % Four distinct real roots at every point, so every index is exercised and an implementation
        % that sorted by |z| rather than by z would get two of them wrong.
        % p(z) = (z+3)(z+1)(z-1)(z-2) shifted by x: roots are {-3,-1,1,2} + x.
            base = poly([-3 -1 1 2]);              % highest power first
            base = fliplr(base);                   % algBranch's layout: ascending in z
            X = [0 0; 0.25 0; -0.5 0];
            for t = 1:size(X,1)
                s = X(t,1);
                % substitute z -> z - s by expanding the shifted product directly
                c = fliplr(poly([-3 -1 1 2] + s));
                P = zeros(1,1,5);  P(1,1,:) = c;
                want = sort([-3 -1 1 2] + s).';
                for bIdx = 1:4
                    testCase.verifyEqual(algBranch(P, X(t,:), bIdx), want(bIdx), 'AbsTol', 1e-10, ...
                        sprintf('shift %g, branch %d', s, bIdx));
                end
            end
            testCase.verifyEqual(numel(base), 5, 'the quartic has five coefficients');
        end

        function theMEASUREDBRIDGEFACEIsReproducedFromItsImplicitForm(testCase)
        % THE FIXTURE THAT MATTERS. DECISIONS.md 2026-09-05 derived, for q1 = |v|^2/2 and
        % q2 = |v-a|^2 + c, the envelope over the tie circle
        %       co f(x) = <2a, x-2a> + R*|x-2a| + 2c ,      R = 2*sqrt(|a|^2 - c) ,
        % and checked it against the primal definition to 1.5e-11. Alg.m stores the same face
        % implicitly as the quadric cone
        %       (z - <2a,x-2a> - 2c)^2 - R^2*|x-2a|^2 = 0 ,   R^2 = 4(|a|^2 - c)  RATIONAL.
        % This asserts that the implicit form with the UPPER branch reproduces the closed form --
        % i.e. that the representation this type is being built around actually holds the face.
            a = [3; 1];  c = -2;                    % |a|^2 - c = 12 > 0, so R^2 = 48, R irrational
            R2 = 4*(a.'*a - c);
            L  = 2*a;                               % the affine part's gradient
            k  = -(L.'*(2*a)) + 2*c;                % so the affine part is <L,x> + k

            % (z - <L,x> - k)^2 - R2*|x - 2a|^2 = 0, expanded into the (x,y,z) coefficient array.
            % Rather than expand by hand -- which is how a fixture silently encodes the same slip
            % as the code -- build it from two elementary pieces and combine them numerically.
            P = zeros(3,3,3);
            % (z - L1 x - L2 y - k)^2
            v = [-k, -L(1), -L(2), 1];              % [1, x, y, z] coefficients of the inner form
            idx = {[1 1 1], [2 1 1], [1 2 1], [1 1 2]};
            for i = 1:4
                for j = 1:4
                    e = idx{i} + idx{j} - 1;
                    P(e(1), e(2), e(3)) = P(e(1), e(2), e(3)) + v(i)*v(j);
                end
            end
            % - R2 * ((x - 2a1)^2 + (y - 2a2)^2)
            P(3,1,1) = P(3,1,1) - R2;
            P(2,1,1) = P(2,1,1) + R2*2*(2*a(1));
            P(1,1,1) = P(1,1,1) - R2*(2*a(1))^2;
            P(1,3,1) = P(1,3,1) - R2;
            P(1,2,1) = P(1,2,1) + R2*2*(2*a(2));
            P(1,1,1) = P(1,1,1) - R2*(2*a(2))^2;

            X = [7 4; 6 1; 6.5 3; 10 -2; 2 5; 6 1.001];
            d = X - (2*a).';
            want = (X*L) + k + sqrt(R2)*sqrt(sum(d.^2, 2));     % the closed form, upper branch
            testCase.verifyEqual(algBranch(P, X, 2), want, 'RelTol', 1e-10, 'AbsTol', 1e-10);

            % and the LOWER branch is the other sign of the norm -- the face that is NOT the
            % envelope. Storing the polynomial without the branch index would not distinguish them,
            % which is the whole reason the index is part of the representation.
            wantLo = (X*L) + k - sqrt(R2)*sqrt(sum(d.^2, 2));
            testCase.verifyEqual(algBranch(P, X, 1), wantLo, 'RelTol', 1e-10, 'AbsTol', 1e-10);
            testCase.verifyGreaterThan(max(want - wantLo), 1, 'the two branches are far apart');
        end

        function aNEGATIVEIndexCountsFromTheTOPAndIsSTABLEWhereAscendingIsNot(testCase)
        % THE CONVENTION THE BRIDGE FACE NEEDED, and the property that justifies it -- both in one
        % fixture, because the second is the whole reason the first exists.
        %
        % p = (z^2 - 1)(z^2 - x) has four real roots for x > 0 and only two for x < 0: the pair
        % +-sqrt(x) LEAVES the real line as x crosses zero. The TOP branch is continuous across
        % that -- it is +1 for x < 1 and sqrt(x) beyond -- while its ASCENDING index jumps from 2
        % to 3, which is exactly the shift that made an ascending FB unable to name a bridge face.
            P = zeros(2,1,5);
            P(1,1,5) = 1;  P(1,1,3) = -1;  P(2,1,3) = -1;  P(1,1,1) = 0;  P(2,1,1) = 1;
            % p = z^4 - z^2 - x z^2 + x  =  (z^2 - 1)(z^2 - x)
            [zHi, hi] = algBranch(P, [0.25 0; 4 0], -1);
            testCase.verifyEqual(zHi, [1; 2], 'AbsTol', 1e-12, 'the top branch is continuous');
            testCase.verifyEqual(hi.nreal, [4; 4], 'four real roots at both points');
            % below zero the middle pair is gone, and the top branch is unchanged
            [zNeg, neg] = algBranch(P, [-4 0], -1);
            testCase.verifyEqual(zNeg, 1, 'AbsTol', 1e-12, 'still the top branch');
            testCase.verifyEqual(neg.nreal, 2, 'and now only two real roots');
            % ...which is what the ASCENDING index cannot survive: 3 here, 2 there, same branch
            testCase.verifyEqual(algBranch(P, [4 0], 3), 1, 'AbsTol', 1e-12);
            testCase.verifyEqual(algBranch(P, [-4 0], 2), 1, 'AbsTol', 1e-12);
            testCase.verifyTrue(isnan(algBranch(P, [-4 0], 3)), ...
                'the ascending index that named it before now names nothing');
            % -2 is the next branch down, and out of range gives NaN rather than an error
            testCase.verifyEqual(algBranch(P, [4 0], -2), 1, 'AbsTol', 1e-12);
            testCase.verifyTrue(isnan(algBranch(P, [-4 0], -5)), 'past the bottom is NaN');
        end

        function anILLFORMEDFACEIsRefusedByNameRatherThanEvaluated(testCase)
        % Every refusal here names the PRODUCER's defect, because none of these can arise from a
        % well-formed AlgCon -- which is exactly why they must not be allowed to return a number.
            Pz = zeros(3,3,3);  Pz(1,1,3) = 1;
            testCase.verifyError(@() algBranch(Pz, [0 0 0], 1), 'algBranch:shape');
            testCase.verifyError(@() algBranch(Pz, [0 0], 0), 'algBranch:branch');
            testCase.verifyError(@() algBranch(Pz, [0 0], 1.5), 'algBranch:branch');
            testCase.verifyError(@() algBranch([], [0 0], 1), 'algBranch:polynomial');
            testCase.verifyError(@() algBranch(zeros(2,2,2,2), [0 0], 1), 'algBranch:polynomial');
            % degree 0 in z: {p = 0} is a condition on (x,y), not a value
            testCase.verifyError(@() algBranch(ones(2,2), [0 0], 1), 'algBranch:noZ');
        end

        function aVANISHINGFIBREIsNaNAndNotAnError(testCase)
        % Where p(x,y,.) is identically zero every z satisfies it, so the face names no value --
        % a legitimate question with no answer. It is reported as NaN with a zero root count,
        % NOT raised: the assembly needs to see it to locate the defect, and stopping hides it.
            P = zeros(2,1,3);
            P(2,1,3) = 1;  P(2,1,1) = -1;          % x*z^2 - x = x*(z^2-1): identically 0 at x = 0
            [z, info] = algBranch(P, [0 0; 1 0], 1);
            testCase.verifyTrue(isnan(z(1)), 'the whole fibre satisfies p there');
            testCase.verifyEqual(info.nreal(1), 0);
            testCase.verifyEqual(z(2), -1, 'AbsTol', 1e-12, 'and the ordinary point still answers');
        end

        function aQUARTICRootIsPolishedToTheExactValue(testCase)
        % #138 note (b): D-153's biconjugate face at (-2.9921875, -1.98828125). The fibre is a quartic
        % whose two top roots are 0.014 apart; the rounded constant term of the double fibre moves
        % the root 1e-8 (the engines gave 7.4747943373 / ...3267 / ...3272). The exact root is
        % 7.47479432762609095... (mpmath, 40 digits). Mirrors python/tests/test_alg_branch_newton_polish.py.
            P = zeros(7, 7, 5);
            P(3,1,1) = -152476749;  P(2,2,1) = 180232938;  P(2,1,1) = -76834413;
            P(1,3,1) = -51389397;  P(1,2,1) = 49142133;  P(1,1,1) = -13934349;
            P(4,1,1) = -141626886;  P(3,2,1) = 240493698;  P(2,3,1) = -128004786;
            P(5,1,1) = -62146755;  P(4,2,1) = 140334156;  P(3,3,1) = -107374914;
            P(1,4,1) = 20653110;  P(2,4,1) = 32844204;  P(1,5,1) = -3366387;
            P(6,1,1) = -9689301;  P(5,2,1) = 30597489;  P(4,3,1) = -31006962;
            P(3,4,1) = 13319298;  P(2,5,1) = -2390985;  P(1,6,1) = 128925;
            P(7,1,1) = 441045;  P(6,2,1) = 67122;  P(5,3,1) = -533133;
            P(4,4,1) = 95388;  P(3,5,1) = 173835;  P(2,6,1) = -82350;
            P(1,7,1) = 10125;  P(3,1,2) = -12744108;  P(2,2,2) = 14391000;
            P(2,1,2) = 853686;  P(1,3,2) = -4867884;  P(1,2,2) = 691578;
            P(1,1,2) = 4252986;  P(4,1,2) = -13300932;  P(3,2,2) = 20528556;
            P(2,3,2) = -11207052;  P(5,1,2) = -3729870;  P(4,2,2) = 7803960;
            P(3,3,2) = -5890260;  P(1,4,2) = 1936548;  P(2,4,2) = 1807416;
            P(1,5,2) = -181710;  P(6,1,2) = 84942;  P(5,2,2) = 39402;
            P(4,3,2) = -89652;  P(3,4,2) = -8940;  P(2,5,2) = 30150;
            P(1,6,2) = -6750;  P(3,1,3) = -239144;  P(2,2,3) = 270288;
            P(2,1,3) = 1560528;  P(1,3,3) = -150696;  P(1,2,3) = -637776;
            P(1,1,3) = 1514052;  P(4,1,3) = -442032;  P(3,2,3) = 617872;
            P(2,3,3) = -326928;  P(1,4,3) = 56880;  P(5,1,3) = 4356;
            P(4,2,3) = 3696;  P(3,3,3) = -3176;  P(2,4,3) = -1680;
            P(1,5,3) = 900;  P(3,1,4) = -17152;  P(2,2,4) = 13824;
            P(2,1,4) = 84480;  P(1,3,4) = -4864;  P(1,2,4) = -39424;
            P(1,1,4) = 130304;  P(1,1,5) = 4096;
            [z, info] = algBranch(P, [-2.9921875 -1.98828125], -1);
            exact = 7.474794327626091;
            testCase.verifyLessThanOrEqual(abs(z - exact), 1e-12 * exact, 'the polished root');
            rr = info.allReal{1};
            testCase.verifyEqual(numel(rr), 2);
            testCase.verifyEqual(rr(2), z, 'the polished root stays the top one');
            testCase.verifyEqual(rr(1), 7.460845998476818, 'AbsTol', 1e-6);
        end

        function aWELLConditionedQuarticRootIsLeftToRoots(testCase)
        % (z - 1)(z - 2)(z - 3)(z - 4): the polish gate skips it, so the answer is roots' own.
            P = zeros(1, 1, 5);
            P(1,1,5) = 1;  P(1,1,4) = -10;  P(1,1,3) = 35;  P(1,1,2) = -50;  P(1,1,1) = 24;
            z = algBranch(P, [0.5 0.5], -1);
            r = roots([1 -10 35 -50 24]);
            testCase.verifyEqual(z, max(real(r)));
        end

        function aDOUBLERootRealOnlyOnALINEIsNotABranch(testCase)
        % #108 residual (D-153): p = (z - 5)((z - 10)^2 + y^2) has the real double root 10 ONLY on
        % the line y = 0; off it the pair is complex on both sides. f** is closed, so its value is
        % the limit from around: the top branch is 5 there, not 10. Before the fix the top branch
        % was 10 on the line and, through rounding, in a ~1e-6 strip next to it.
            P = zeros(1, 3, 4);
            P(1,1,4) = 1;  P(1,1,3) = -25;  P(1,1,2) = 200;  P(1,3,2) = 1;  P(1,1,1) = -500;  P(1,3,1) = -5;
            for y = [0 1e-9 1e-7 1e-6]
                testCase.verifyEqual(algBranch(P, [0.3 y], -1), 5, 'AbsTol', 1e-9, sprintf('y = %g', y));
            end
        end

        function aDOUBLERootOfTwoCROSSINGBranchesIsKept(testCase)
        % The control: p = (z - 5)((z - 10)^2 - y^2) has two REAL branches 10 +- y crossing on y = 0,
        % so the double root 10 is a value there and stays the top branch.
            P = zeros(1, 3, 4);
            P(1,1,4) = 1;  P(1,1,3) = -25;  P(1,1,2) = 200;  P(1,3,2) = -1;  P(1,1,1) = -500;  P(1,3,1) = 5;
            [z, info] = algBranch(P, [0.3 0], -1);
            testCase.verifyEqual(z, 10, 'AbsTol', 1e-6);
            testCase.verifyEqual(info.nreal, 3);
        end

        function aGENUINEMultipleRootIsReturnedToFullPrecision(testCase)
        % The poly2 kink's face at its jump vertex (1,2), (z - 1)^2 (169 z + 1703): f** = 1 is the
        % double root, which rounding returned as 1.0000000256 (Python/Rust); (z - 1)^3 (z + 1).
            P = zeros(1, 1, 4);  P(1,1,4) = 169;  P(1,1,3) = 1365;  P(1,1,2) = -3237;  P(1,1,1) = 1703;
            [z, info] = algBranch(P, [0.3 0.7], -1);
            testCase.verifyLessThanOrEqual(abs(z - 1), 4e-16);
            testCase.verifyEqual(info.nreal, 3);
            P = zeros(1, 1, 5);  P(1,1,5) = 1;  P(1,1,4) = -2;  P(1,1,2) = 2;  P(1,1,1) = -1;
            [z, info] = algBranch(P, [0.3 0.7], -1);
            testCase.verifyLessThanOrEqual(abs(z - 1), 4e-16);
            testCase.verifyEqual(info.nreal, 4);
        end

        function aMULTIPLERootAtZEROIsZero(testCase)
        % z^2 (z + 1): the double root is z = 0 exactly. Bisecting toward it reached subnormal
        % endpoints, which ratQ.dyadicParts cannot write: a Java exception on D-069.
            P = zeros(1, 1, 4);  P(1,1,4) = 1;  P(1,1,3) = 1;
            [z, info] = algBranch(P, [0.3 0.7], -1);
            testCase.verifyEqual(z, 0);
            testCase.verifyEqual(info.allReal{1}(:).', [-1 0 0]);
        end
    end
end
