/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2018-2019 OpenCFD Ltd.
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

#include "opaqueReflective.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(opaqueReflective, 0);
        addToRunTimeSelectionTable
        (
            boundaryRadiationPropertiesPatch,
            opaqueReflective,
            dictionary
        );
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::opaqueReflective::opaqueReflective
(
    const dictionary& dict,
    const polyPatch& pp
)
:
    boundaryRadiationPropertiesPatch(dict, pp)
{
    const dictionary& absorptionDict =
        dict.subDict("wallAbsorptionEmissionModel");

    absorptionEmission_.reset
    (
        wallAbsorptionEmissionModel::New(absorptionDict, pp).ptr()
    );

    const label bandNum = wallAbsorptionEmissionModel::nBands;

    refractiveIndexFunc_.resize(bandNum);

    refractiveIndexNbrFunc_.resize(bandNum);

    absorptiveIndexFunc_.resize(bandNum);

    absorptiveIndexNbrFunc_.resize(bandNum);

    if(bandNum == 1)
    {
        refractiveIndexFunc_.set
        (
            0,
            Function1<scalar>::NewIfPresent("n", dict)
        );

        refractiveIndexNbrFunc_.set
        (
            0,
            Function1<scalar>::NewIfPresent("nNbr", dict)
        );

        absorptiveIndexNbrFunc_.set
        (
            0,
            Function1<scalar>::NewIfPresent("kNbr", dict)
        );
    }
    else
    {
        const dictionary* dictPtr = dict.findDict("band_0");
        if(dictPtr)
        {
            forAll(refractiveIndexFunc_, i)
            {
                const dictionary& bandDict = dict.subDict("band_" + Foam::name(i));
                    
                refractiveIndexFunc_.set
                (
                    i,
                    Function1<scalar>::New("n", bandDict)
                );

                refractiveIndexNbrFunc_.set
                (
                    i,
                    Function1<scalar>::New("nNbr", bandDict)
                );

                absorptiveIndexNbrFunc_.set
                (
                    i,
                    Function1<scalar>::New("kNbr", bandDict)
                );
            }
        }
        else
        {
            scalarList n(bandNum);
            scalarList nNbr(bandNum);
            scalarList kNbr(bandNum);
            read(dict, "n", n);
            read(dict, "nNbr", nNbr);
            read(dict, "kNbr", kNbr);
            forAll(refractiveIndexFunc_, i)
            {
                refractiveIndexFunc_.set
                (
                    i,
                    new Function1Types::Constant<scalar>("n", n[i])
                );

                refractiveIndexNbrFunc_.set
                (
                    i,
                    new Function1Types::Constant<scalar>("nNbr", nNbr[i])
                );

                absorptiveIndexNbrFunc_.set
                (
                    i,
                    new Function1Types::Constant<scalar>("kNbr", kNbr[i])
                );
            }
        }
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::scalarField> Foam::radiation::opaqueReflective::e
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    return absorptionEmission_->e(bandI, dir, T);
}


Foam::scalar Foam::radiation::opaqueReflective::e
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    return absorptionEmission_->e(faceI, bandI, dir, T);
}


Foam::tmp<Foam::scalarField> Foam::radiation::opaqueReflective::a
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    return absorptionEmission_->a(bandI, dir, T);
}


Foam::scalar Foam::radiation::opaqueReflective::a
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    return absorptionEmission_->a(faceI, bandI, dir, T);
}


Foam::tmp<Foam::scalarField> Foam::radiation::opaqueReflective::t
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    return tmp<scalarField>::New(pp_.size(), Zero);
}


Foam::scalar Foam::radiation::opaqueReflective::t
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    return Zero;
}

Foam::tmp<Foam::scalarField> 
Foam::radiation::opaqueReflective::rho
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    return 1.0 -  a(bandI, dir, T);
}

Foam::scalar Foam::radiation::opaqueReflective::rho
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    return 1.0 - a(faceI, bandI, dir, T);
}

Foam::tmp<Foam::scalarField> Foam::radiation::opaqueReflective::rSpec
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    return (1.0 - fd_)*(1.0 -  a(bandI, dir, T));
}

Foam::scalar Foam::radiation::opaqueReflective::rSpec
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    return (1.0 - fd_)*(1.0 - a(faceI, bandI, dir, T));
}


Foam::tmp<Foam::scalarField> Foam::radiation::opaqueReflective::rDiff
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    return fd_*(1.0 -  a(bandI, dir, T));
}


Foam::scalar Foam::radiation::opaqueReflective::rDiff
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    return fd_*(1.0 - a(faceI, bandI, dir, T));
}


bool Foam::radiation::opaqueReflective::isGrey() const
{
    return absorptionEmission_->isGrey();
}

// ************************************************************************* //
