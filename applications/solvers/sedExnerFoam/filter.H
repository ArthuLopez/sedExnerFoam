/*---------------------------------------------------------------------------* \
Copyright (C) 2026 Arthur Lopez,Matthias Renaud, Cyrille Bonamy, Julien Chauchat
                   and contributors

License
    This file is part of ScourFOAM.

    ScourFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    ScourFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with ScourFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

template<class Field>
inline Field calculateLaplacian
(
    const Field& value,
    const projectedFaMesh& meshProj
)
{
    typedef typename Field::value_type valueType;

    Field laplValue(value);
    laplValue = Zero;

    const scalarField& SfProj = meshProj.S();
    const vectorField& xFacesProj = meshProj.areaCentres();
    const vectorField& LeProj = meshProj.Le();

    const labelList& owner = meshProj.edgeOwner();
    const labelList& neighbour = meshProj.edgeNeighbour();

    for (label edgei = 0; edgei < meshProj.nInternalEdges(); edgei++)
    {
        const vector Xon =
            xFacesProj[neighbour[edgei]]
          - xFacesProj[owner[edgei]];

        const valueType gradValue =
            (
                (value[neighbour[edgei]] - value[owner[edgei]])
              * (Xon & LeProj[edgei])
            )
          / Foam::magSqr(Xon);

        laplValue[owner[edgei]] +=
            gradValue / SfProj[owner[edgei]];

        laplValue[neighbour[edgei]] -=
            gradValue / SfProj[neighbour[edgei]];
    }

    return laplValue;
}

template<class Field>
inline Field filterField
(
    const label N,
    const scalar alpha,
    const Field& value,
    const projectedFaMesh& meshProj
)
{
    Field returnValue(value);

    const vectorField& xFacesProj = meshProj.areaCentres();

    const labelList& owner = meshProj.edgeOwner();
    const labelList& neighbour = meshProj.edgeNeighbour();

    scalar dl = Foam::VGREAT;

    for (label edgei = 0; edgei < meshProj.nInternalEdges(); edgei++)
    {
        scalar newdl = Foam::mag
        (
            xFacesProj[neighbour[edgei]]
          - xFacesProj[owner[edgei]]
        );

        if (newdl < dl)
        {
            dl = newdl;
        }
    }

    scalar Kex = Foam::sqr(dl) * alpha;

    for (label j = 0; j < N; j++)
    {
        Field laplValue =
            calculateLaplacian(returnValue, meshProj);

        returnValue += Kex * laplValue;
    }

    return returnValue;
}

template<class Field>
inline scalar weightedDot
(
    const Field& a,
    const Field& b,
    const scalarField& Sf
)
{
    return Foam::sum
    (
        Sf * a * b
    );
}


template<class Field>
inline Field solveBiharmonicImplicit
(
    const Field& value,
    const scalar Kbi,
    const projectedFaMesh& meshProj
)
{
    const scalarField& SfProj = meshProj.S();

    const label maxIter = value.size();
    const scalar tolerance = 1e-10;

    // Initial solution
    Field x(value);

    // Compute initial residual: r = b - A*x
    Field laplValue =
        calculateLaplacian(x, meshProj);

    Field biharmonicValue =
        calculateLaplacian(laplValue, meshProj);

    Field r(-Kbi*biharmonicValue);

    Field p(r);

    scalar rr = weightedDot(r, r, SfProj);

    const scalar rr0 = rr;

    // Conjugate Gradient iterations
for (label iter = 0; iter < maxIter; iter++)
{
    // Check convergence first
    if (Foam::sqrt(rr/rr0) < tolerance)
    {
        break;
    }

    Field laplP =
        calculateLaplacian(p, meshProj);

    Field biharmonicP =
        calculateLaplacian(laplP, meshProj);

    Field Ap(p);

    Ap += Kbi*biharmonicP;

    scalar pAp = weightedDot(p, Ap, SfProj);

    // Check positive definiteness
    if (pAp <= 0)
    {
        FatalErrorInFunction
            << "Biharmonic CG: negative or zero pAp = "
            << pAp
            << exit(FatalError);
    }

    scalar alphaCG = rr/pAp;

    x += alphaCG*p;

    r -= alphaCG*Ap;

    scalar rrNew = weightedDot(r, r, SfProj);

    scalar betaCG = rrNew/rr;

    p = r + betaCG*p;

    rr = rrNew;

    Info<< "Biharmonic CG iteration: " << iter
        << ", relative residual: "
        << Foam::sqrt(rr/rr0)
        << endl;
}

if (Foam::sqrt(rr/rr0) >= tolerance)
{
    WarningInFunction
        << "Biharmonic CG did not converge after "
        << maxIter
        << " iterations. Final relative residual: "
        << Foam::sqrt(rr/rr0)
        << endl;
}

return x;

}

template<class Field>
inline Field biharmonicFilter
(
    const label N,
    const scalar alpha,
    const Field& value,
    const projectedFaMesh& meshProj
)
{
    Field returnValue(value);

    const vectorField& xFacesProj =
        meshProj.areaCentres();

    const labelList& owner =
        meshProj.edgeOwner();

    const labelList& neighbour =
        meshProj.edgeNeighbour();

    scalar dl = Foam::VGREAT;

    for
    (
        label edgei = 0;
        edgei < meshProj.nInternalEdges();
        edgei++
    )
    {
        scalar newdl = Foam::mag
        (
            xFacesProj[neighbour[edgei]]
          - xFacesProj[owner[edgei]]
        );

        if (newdl < dl)
        {
            dl = newdl;
        }
    }

    // Biharmonic coefficient

    scalar Kbi = Foam::pow4(dl)*alpha;

    // Implicit filtering iterations

    for (label j = 0; j < N; j++)
    {
        returnValue =
            solveBiharmonicImplicit
            (
                returnValue,
                Kbi,
                meshProj
            );
    }

    return returnValue;
}
