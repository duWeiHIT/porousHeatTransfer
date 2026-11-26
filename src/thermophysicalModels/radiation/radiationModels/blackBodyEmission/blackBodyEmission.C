/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "blackBodyEmission.H"
#include "physicoChemicalConstants.H"

using namespace Foam::constant;

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //
//dw::Modify
const Foam::List<Foam::Tuple2<Foam::scalar, Foam::scalar>>
Foam::radiation::blackBodyEmission::emissivePowerTable
{
    {  500,  1.2985e-9 },
    {  550,  1.3491e-8 },
    {  600,  9.2921e-8 },
    {  650,  4.6733e-7 },
    {  700,  1.8384e-6 },
    {  750,  5.9480e-6 },
    {  800,  1.6433e-5 },
    {  850,  3.9897e-5 },
    {  900,  8.7020e-5 },
    {  950,  1.7352e-4 },
    {  1000, 3.2075e-4 },
    {  1050, 5.5581e-4 },
    {  1100, 9.1170e-4 },
    {  1150, 1.4328e-3 },
    {  1200, 2.1341e-3 },
    {  1250, 3.0841e-3 },
    {  1300, 4.3162e-3 },
    {  1350, 5.8719e-3 },
    {  1400, 7.7900e-3 },
    {  1450, 1.0106e-2 },
    {  1500, 1.2850e-2 },
    {  1550, 1.6047e-2 },
    {  1600, 1.9718e-2 },
    {  1650, 2.3878e-2 },
    {  1700, 2.8533e-2 },
    {  1750, 3.3688e-2 },
    {  1800, 3.9341e-2 },
    {  1850, 4.5484e-2 },
    {  1900, 5.2107e-2 },
    {  1950, 5.9194e-2 },
    {  2000, 6.6728e-2 },
    {  2050, 7.4688e-2 },
    {  2100, 8.3051e-2 },
    {  2150, 9.1793e-2 },
    {  2200, 0.10089 },
    {  2250, 0.11031 },
    {  2300, 0.12003 },
    {  2350, 0.13002 },
    {  2400, 0.14025 },
    {  2450, 0.15071 },
    {  2500, 0.16135 },
    {  2550, 0.17216 },
    {  2600, 0.18312 },
    {  2650, 0.19419 },
    {  2700, 0.20535 },
    {  2750, 0.21659 },
    {  2800, 0.22789 },
    {  2850, 0.23921 },
    {  2900, 0.25056 },
    {  2950, 0.26190 },
    {  3000, 0.27322 },
    {  3050, 0.28452 },
    {  3100, 0.29577 },
    {  3150, 0.30697 },
    {  3200, 0.31809 },
    {  3250, 0.32914 },
    {  3300, 0.34010 },
    {  3350, 0.35096 },
    {  3400, 0.36172 },
    {  3450, 0.37237 },
    {  3500, 0.38290 },
    {  3550, 0.39331 },
    {  3600, 0.40359 },
    {  3650, 0.41374 },
    {  3700, 0.42375 },
    {  3750, 0.43363 },
    {  3800, 0.44337 },
    {  3850, 0.45296 },
    {  3900, 0.46241 },
    {  3950, 0.47171 },
    {  4000, 0.48086 },
    {  4050, 0.48987 },
    {  4100, 0.49872 },
    {  4150, 0.50743 },
    {  4200, 0.51600 },
    {  4300, 0.53267 },
    {  4400, 0.54877 },
    {  4500, 0.56429 },
    {  4600, 0.57925 },
    {  4700, 0.59366 },
    {  4800, 0.60753 },
    {  4900, 0.62088 },
    {  5000, 0.63372 },
    {  5100, 0.64606 },
    {  5200, 0.65794 },
    {  5300, 0.66935 },
    {  5400, 0.68033 },
    {  5500, 0.69087 },
    {  5600, 0.70101 },
    {  5700, 0.71076 },
    {  5800, 0.72012 },
    {  5900, 0.72913 },
    {  6000, 0.73778 },
    {  6100, 0.74610 },
    {  6200, 0.75410 },
    {  6300, 0.76180 },
    {  6400, 0.76920 },
    {  6500, 0.77631 },
    {  6600, 0.78316 },
    {  6700, 0.78975 },
    {  6800, 0.79609 },
    {  6900, 0.80219 },
    {  7000, 0.80807 },
    {  7100, 0.81373 },
    {  7200, 0.81918 },
    {  7300, 0.82443 },
    {  7400, 0.82949 },
    {  7500, 0.83436 },
    {  7600, 0.83906 },
    {  7700, 0.84359 },
    {  7800, 0.84796 },
    {  7900, 0.85218 },
    {  8000, 0.85625 },
    {  8100, 0.86017 },
    {  8200, 0.86396 },
    {  8300, 0.86762 },
    {  8400, 0.87115 },
    {  8500, 0.87456 },
    {  8600, 0.87786 },
    {  8700, 0.88105 },
    {  8800, 0.88413 },
    {  8900, 0.88711 },
    {  9000, 0.88999 },
    {  9100, 0.89277 },
    {  9200, 0.89547 },
    {  9300, 0.89807 },
    {  9400, 0.90060 },
    {  9500, 0.90304 },
    {  9600, 0.90541 },
    {  9700, 0.90770 },
    {  9800, 0.90992 },
    {  9900, 0.91207 },
    { 10000, 0.91415 },
    { 12000, 0.94505 },
    { 15000, 0.96893 },
    { 20000, 0.98555 },
    { 30000, 0.99529 },
    { 40000, 0.99792 },
    { 50000, 0.99890 },
    { 55000, 0.99917 },
    { 60000, 0.99935 },
    { 65000, 0.99949 },
    { 70000, 0.99959 },
    { 75000, 0.99966 },
    { 80000, 0.99972 },
    { 85000, 0.99977 },
    { 90000, 0.99981 },
    { 95000, 0.99984 },
    { 100000, 0.99986 }
};
//dw::End

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::blackBodyEmission::blackBodyEmission
(
    const label nLambda,
    const volScalarField& T
)
:
    table_
    (
        emissivePowerTable,
        bounds::repeatableBounding::CLAMP,
        "blackBodyEmissivePower"
    ),
    C1_("C1", dimensionSet(1, 4, 3, 0, 0, 0, 0), 3.7417718e-16),
    C2_("C2", dimensionSet(0, 1, 0, 1, 0, 0, 0), 1.4387768e-2),
    Eb_
    (
        IOobject
        (
            "Eb",
            T.mesh().time().timeName(),
            T.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        physicoChemical::sigma*pow4(T)
    ),
    T_(T),
    Grey_(nLambda == 1)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::radiation::blackBodyEmission::~blackBodyEmission()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::radiation::blackBodyEmission::fLambdaT
(
    const scalar lambdaT
) const
{
    //dw::Modify (using nm instead of m for wavelength)
    return table_(lambdaT);
    //dw::End
}

//dw::Modify and Add
Foam::tmp<Foam::scalarField>
Foam::radiation::blackBodyEmission::deltaLambdaT
(
    const scalarField& Tp,
    const Vector2D<scalar>& band
) const
{
    auto tdeltaLambdaT = tmp<scalarField>::New(Tp.size(), 1.0);

    if(!Grey_)
    {
        scalarField& deltaLambdaTf = tdeltaLambdaT.ref();
        forAll(Tp, i)
        {
            deltaLambdaTf[i] = fLambdaT(band[1]*Tp[i]) - fLambdaT(band[0]*Tp[i]);
        }
    }

    return tdeltaLambdaT;
}

Foam::tmp<Foam::volScalarField>
Foam::radiation::blackBodyEmission::deltaLambdaT
(
    const Vector2D<scalar>& band
) const
{
    auto tdeltaLambdaT = volScalarField::New
    (
        "deltaLambdaT",
        IOobject::NO_REGISTER,
        T_.mesh(),
        dimensionedScalar("deltaLambdaT", dimless, 1.0)
    );

    if (!Grey_)
    {
        scalarField& deltaLambdaTf = tdeltaLambdaT.ref();

        forAll(T_, i)
        {
            deltaLambdaTf[i] = fLambdaT(band[1]*T_[i]) - fLambdaT(band[0]*T_[i]);
        }
    }

    return tdeltaLambdaT;
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::blackBodyEmission::EbDeltaLambdaT
(
    const Vector2D<scalar>& band
) const
{
    // auto Eb = volScalarField::New
    // (
    //     "EbDeltaLambdaT",
    //     IOobject::NO_REGISTER,
    //     Eb_
    // );

    tmp<volScalarField> tEb
    (
        new volScalarField 
        (
            IOobject
            (
                "EbDeltaLambdaT",
                Eb_.instance(),
                Eb_.local(),
                Eb_.db(),
                IOobjectOption::NO_READ,
                IOobjectOption::NO_WRITE,
                IOobjectOption::NO_REGISTER
            ),
            Eb_
        )
    );

    if (!Grey_)
    {
        scalarField& Ebif = tEb.ref();

        forAll(T_, i)
        {
            Ebif[i] *= fLambdaT(band[1]*T_[i]) - fLambdaT(band[0]*T_[i]);
        }

        volScalarField::Boundary& EbBf = tEb.ref().boundaryFieldRef();

        forAll(EbBf, patchi)
        {
            fvPatchScalarField& EbPf = EbBf[patchi];
        // Exclude processor patches
            if (!EbPf.coupled())
            {
                const scalarField& Tpf = T_.boundaryField()[patchi];

                forAll(EbPf, facei)
                {
                    const scalar T1 = fLambdaT(band[1]*Tpf[facei]);
                    const scalar T2 = fLambdaT(band[0]*Tpf[facei]);

                    EbPf[facei] *= T1 - T2;
                }
            }
        }
    }

    return tEb;
}
//dw::End

void Foam::radiation::blackBodyEmission::correct()
{
    Eb_ = physicoChemical::sigma*pow4(T_);
}


// ************************************************************************* //
