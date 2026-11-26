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

#include "semiTransparent.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(semiTransparent, 0);
        addToRunTimeSelectionTable
        (
            boundaryRadiationPropertiesPatch,
            semiTransparent,
            dictionary
        );
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::semiTransparent::semiTransparent
(
    const dictionary& dict,
    const polyPatch& pp
)
:
    boundaryRadiationPropertiesPatch(dict, pp)
{
    const dictionary& transprantDict =
        dict.subDict("wallTransmissivityModel");

    transmissivity_.reset
    (
        wallTransmissivityModel::New(transprantDict, pp).ptr()
    );

    const label bandNum = wallTransmissivityModel::nBands;

    refractiveIndexFunc_.resize(bandNum);

    refractiveIndexNbrFunc_.resize(bandNum);

    absorptiveIndexFunc_.resize(bandNum);

    absorptiveIndexNbrFunc_.resize(bandNum);

    if(bandNum == 1)
    {
        refractiveIndexFunc_.set
        (
            0,
            Function1<scalar>::New("n", dict)
        );

        refractiveIndexNbrFunc_.set
        (
            0,
            Function1<scalar>::New("nNbr", dict)
        );

        absorptiveIndexNbrFunc_.set
        (
            0,
            Function1<scalar>::New("kNbr", dict)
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

Foam::tmp<Foam::scalarField> Foam::radiation::semiTransparent::e
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    return tmp<scalarField>::New(pp_.size(), Zero);
}

Foam::scalar Foam::radiation::semiTransparent::e
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    return 0.0;
}

Foam::tmp<Foam::scalarField>
Foam::radiation::semiTransparent::a
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    return tmp<scalarField>::New(pp_.size(), Zero);
}

Foam::scalar Foam::radiation::semiTransparent::a
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    return 0.0;
}

Foam::tmp<Foam::scalarField> Foam::radiation::semiTransparent::t
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    if(diffuse_)
    {
        return transmissivity_->t(bandI, dir, T);
    }

    return 1.0 - rho(bandI, dir, T);
}

Foam::scalar Foam::radiation::semiTransparent::t
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    if(diffuse_)
    {
        return transmissivity_->t(faceI, bandI, dir, T);
    }

    return 1.0 - rho(faceI, bandI, dir, T);
}

Foam::tmp<Foam::scalarField>
Foam::radiation::semiTransparent::rho
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    //-Calculate reflectivity from electromagnetic theory
    if(!diffuse_)
    {
        tmp<scalarField> trho
        (
            new scalarField(pp_.size(),0.0)
        );

        scalarField& rho = trho.ref();

        const vectorField& nf = pp_.faceNormals();
        const scalarField n1 = n(bandI, T);
        const scalarField n2 = nNbr(bandI, T);
        const vectorField* rayDir = &nf;
        if(dir)
        {
            rayDir = dir;
        }

        forAll(rho, i)
        {
            const scalar cosThetaIn = mag(nf[i] & (*rayDir)[i]);
            const scalar sinThetaIn = sqrt(1.0 - cosThetaIn*cosThetaIn);

            const scalar sinThetaOut = sinThetaIn*n1[i]/n2[i];
            if(sinThetaOut >= 1)
            {
                //- Total internal reflection
                rho[i] = 1.0 - fd_;
            }
            else
            {
                //-Calculate reflectivity from electromagnetic theory
                // Eq.(2-96) in Modest M.F. and Mazumder S. Radiative Heat Transfer, 4th ed., 2022.
                const scalar cosThetaOut = Foam::sqrt(1.0 - sinThetaOut*sinThetaOut);
                const scalar S1 = n1[i]*cosThetaOut - n2[i]*cosThetaIn;
                const scalar S2 = n1[i]*cosThetaOut + n2[i]*cosThetaIn;
                const scalar P1 = n1[i]*cosThetaIn - n2[i]*cosThetaOut;
                const scalar P2 = n1[i]*cosThetaIn + n2[i]*cosThetaOut;
                rho[i] = 0.5*(Foam::sqr(S1/S2) + Foam::sqr(P1/P2));
                rho[i] *= 1.0 - fd_;
            }
        }

        return trho;
    }
    else
    {
        return 1.0 - transmissivity_->t(bandI, dir, T);
    }
}

Foam::scalar Foam::radiation::semiTransparent::rho
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    if(!diffuse_)
    {
        //-Calculate reflectivity from electromagnetic theory
        // Eq.(2-96) in Modest M.F. and Mazumder S. Radiative Heat Transfer, 4th ed., 2022.
        const scalar n1 = n(bandI, T);
        const scalar n2 = nNbr(bandI, T);
        const vector& nf = pp_.faceNormals()[faceI];
        const scalar cosThetaIn = mag(nf & dir);
        const scalar sinThetaIn = sqrt(1.0 - cosThetaIn*cosThetaIn);
        const scalar sinThetaOut = sinThetaIn*n1/n2;
        if(sinThetaOut >= 1)
        {
            //- Total internal reflection
            return 1.0 - fd_;
        }
        const scalar cosThetaOut = Foam::sqrt(1.0 - sinThetaOut*sinThetaOut);
        const scalar S1 = n1*cosThetaOut - n2*cosThetaIn;
        const scalar S2 = n1*cosThetaOut + n2*cosThetaIn;
        const scalar P1 = n1*cosThetaIn - n2*cosThetaOut;
        const scalar P2 = n1*cosThetaIn + n2*cosThetaOut;
        
        return 0.5*(1.0 - fd_)*(Foam::sqr(S1/S2) + Foam::sqr(P1/P2));
    }
    else
    {
        return 1.0 - transmissivity_->t(faceI, bandI, dir, T);
    }
}

Foam::tmp<Foam::scalarField>
Foam::radiation::semiTransparent::rSpec
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    return (1 - fd_)*rho(bandI, dir, T);
}

Foam::scalar Foam::radiation::semiTransparent::rSpec
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    return (1 - fd_)*rho(faceI, bandI, dir, T);
}

Foam::tmp<Foam::scalarField>
Foam::radiation::semiTransparent::rDiff
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    return fd_*rho(bandI, dir, T);
}

Foam::scalar Foam::radiation::semiTransparent::rDiff
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    return fd_*rho(faceI, bandI, dir, T);
}

bool Foam::radiation::semiTransparent::isGrey() const
{
    return transmissivity_->isGrey();
}

// ************************************************************************* //
