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

#include "thinFilm.H"
#include "radiationModel.H"
#include "mathematicalConstants.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(thinFilm, 0);
        addToRunTimeSelectionTable
        (
            boundaryRadiationPropertiesPatch,
            thinFilm,
            dictionary
        );
    }
}

using namespace Foam::constant::mathematical;
// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::thinFilm::thinFilm
(
    const dictionary& dict,
    const polyPatch& pp
)
:
    boundaryRadiationPropertiesPatch(dict, pp),
    semiTransparent_(false),
    deltaf_(dict.get<scalar>("deltaf"))
{
    const dictionary& parent = dict.parent();

    const word& type = parent.getWord("type");
    
    if(type == "semiTransparent")
    {
        semiTransparent_ = true;
        const dictionary& transprantDict =
            dict.subDict("wallTransmissivityModel");
        transmissivity_.reset
        (
            wallTransmissivityModel::New(transprantDict, pp).ptr()
        );
    }
    else
    {
        const dictionary& absorptionDict =
            dict.subDict("wallAbsorptionEmissionModel");

        absorptionEmission_.reset
        (
            wallAbsorptionEmissionModel::New(absorptionDict, pp).ptr()
        );
    }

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
            Function1<scalar>::New("n", dict)
        );

        refractiveIndexNbrFunc_.set
        (
            0,
            Function1<scalar>::New("nNbr", dict)
        );

        absorptiveIndexFunc_.set
        (
            0,
            Function1<scalar>::New("k", dict)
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
                
                absorptiveIndexFunc_.set
                (
                    i,
                    Function1<scalar>::New("k", bandDict)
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
            scalarList k(bandNum);
            scalarList nNbr(bandNum);
            scalarList kNbr(bandNum);
            read(dict, "n", n);
            read(dict, "nNbr", nNbr);
            read(dict, "k", k);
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

                absorptiveIndexFunc_.set
                (
                    i,
                    new Function1Types::Constant<scalar>("k", k[i])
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

Foam::tmp<Foam::scalarField> Foam::radiation::thinFilm::e
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    if(diffuse_)
    {
        return absorptionEmission_->a(bandI, dir, T);
    }

    return 1.0 - rho(bandI, dir, T);
}

Foam::scalar Foam::radiation::thinFilm::e
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    if(diffuse_)
    {
        return absorptionEmission_->a(faceI, bandI, dir, T);
    }

    return 1.0 - rho(faceI, bandI, dir, T);
}

Foam::tmp<Foam::scalarField>
Foam::radiation::thinFilm::a
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    if(diffuse_)
    {
        return absorptionEmission_->a(bandI, dir, T);
    }

    return 1.0 - rho(bandI, dir, T);
}

Foam::scalar Foam::radiation::thinFilm::a
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    if(diffuse_)
    {
        return absorptionEmission_->a(faceI, bandI, dir, T);
    }

    return 1.0 - rSpec(faceI, bandI, dir, T);
}

Foam::tmp<Foam::scalarField> Foam::radiation::thinFilm::t
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    tmp<scalarField> tTau
    (
        new scalarField(pp_.size(), 0.0)
    );

    scalarField& tau = tTau.ref();
        
    const scalarField n1 = n(bandI, T);
    // n2 = 1
    const vectorField& nf = pp_.faceNormals();
    scalarField cosThetaIn(pp_.size(), 0.0);
    if(dir)
    {
        cosThetaIn = (*dir) & nf;
        cosThetaIn *= -1;
    }
    const scalarField sinThetaIn = sqrt(1.0 - sqr(cosThetaIn));
    forAll(tau, i)
    {
        const scalar sinThetaOut = sinThetaIn[i]*n1[i];

        if(sinThetaOut >= 1)
        {
            //- Total internal reflection
            tau[i] = 0.0;
        }
        else
        {
            //-Calculate reflectivity from electromagnetic theory
            // Eq.(2-96) in Modest M.F. and Mazumder S. Radiative Heat Transfer, 4th ed., 2022.
            const scalar cosThetaOut = Foam::sqrt(1.0 - sinThetaOut*sinThetaOut);
            const scalar S1 = n1[i]*cosThetaOut - cosThetaIn[i];
            const scalar S2 = n1[i]*cosThetaOut + cosThetaIn[i];
            const scalar P1 = n1[i]*cosThetaIn[i] - cosThetaOut;
            const scalar P2 = n1[i]*cosThetaIn[i] + cosThetaOut;
            const scalar rho = 0.5*(Foam::sqr(S1/S2) + Foam::sqr(P1/P2));
            tau[i] = 1.0 - rho;
        }
    }

    return tTau;
}

Foam::scalar Foam::radiation::thinFilm::t
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    //-Calculate reflectivity from electromagnetic theory
    // Eq.(2-96) in Modest M.F. and Mazumder S. Radiative Heat Transfer, 4th ed., 2022.
    const scalar n1 = n(bandI, T);
    // n2 = 1.0
    const vector& nf = pp_.faceNormals()[faceI];
    const scalar cosThetaIn = -(nf & dir);

    const scalar sinThetaIn = sqrt(1.0 - cosThetaIn*cosThetaIn);
    const scalar sinThetaOut = sinThetaIn*n1;
    if(sinThetaOut >= 1)
    {
        //- Total internal reflection
        return 0.0;
    }
    
    const scalar cosThetaOut = Foam::sqrt(1.0 - sinThetaOut*sinThetaOut);
    const scalar S1 = n1*cosThetaOut - cosThetaIn;
    const scalar S2 = n1*cosThetaOut + cosThetaIn;
    const scalar P1 = n1*cosThetaIn - cosThetaOut;
    const scalar P2 = n1*cosThetaIn + cosThetaOut;
    const scalar rho = 0.5*(Foam::sqr(S1/S2) + Foam::sqr(P1/P2));
        
    return 1.0 - rho;   
}

Foam::tmp<Foam::scalarField>
Foam::radiation::thinFilm::rho
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    if(!diffuse_)
    {
        tmp<scalarField> trho
        (
            new scalarField(pp_.size(), 0.0)
        );

        scalarField& rho = trho.ref();

        if(semiTransparent_)
        {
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
                    rho[i] = 1.0;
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
                }
            }
        }
        else
        {
            //- Calculate reflectivity using electromagnetic theory
            // Eq.(2.107) and (2.103), in
            // Modest M.F. and Mazumder S. Radiative Heat Transfer, 4th ed., 2022.
            const scalarField n1 = n(bandI, T);
            const scalarField n2 = nNbr(bandI, T);
            const scalarField k2 = kNbr(bandI, T);

            const vectorField& nf = pp_.faceNormals();
            scalarField cosThetaIn(pp_.size(), 0.0);
            if(dir)
            {
                cosThetaIn = mag((*dir) & nf);
            }
            const scalarField sinThetaIn2 = 1.0 - cosThetaIn*cosThetaIn;
            const scalarField C1 = n2*n2 - k2*k2 - sinThetaIn2;
            const scalarField P2 = 0.5*(sqrt(C1*C1 + sqr(2.0*n2*k2)) + C1);
            const scalarField Q2 = P2 - C1;

            const scalarField P = sqrt(P2);
            const scalarField CT = n1*cosThetaIn;
            const scalarField C2 = n1*sinThetaIn2/(cosThetaIn + VSMALL);

            const scalarField rhoS = (sqr((CT - P)) + Q2)/(sqr((CT + P)) + Q2);
            const scalarField rhoP = (sqr(P - C2) + Q2)/(sqr(P + C2) + Q2);
            rho = 0.5*(rhoS + rhoP);
        }
        
        return trho;
    }
    else
    {
        if(semiTransparent_)
        {
            return 1.0 - transmissivity_->t(bandI, dir, T);
        }
        else
        {
            return 1.0 - absorptionEmission_->a(bandI, dir, T);
        }
    }
}

Foam::scalar Foam::radiation::thinFilm::rho
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    if(!diffuse_)
    {
        if(semiTransparent_)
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
                return 1.0;
            }
            const scalar cosThetaOut = Foam::sqrt(1.0 - sinThetaOut*sinThetaOut);
            const scalar S1 = n1*cosThetaOut - n2*cosThetaIn;
            const scalar S2 = n1*cosThetaOut + n2*cosThetaIn;
            const scalar P1 = n1*cosThetaIn - n2*cosThetaOut;
            const scalar P2 = n1*cosThetaIn + n2*cosThetaOut;
            
            return 0.5*(Foam::sqr(S1/S2) + Foam::sqr(P1/P2));
        }
        else
        {
            //- Calculate reflectivity using electromagnetic theory
            // Eq.(2.107) and (2.103), in
            // Modest M.F. and Mazumder S. Radiative Heat Transfer, 4th ed., 2022.
            const scalar n1 = n(bandI, T);
            const scalar n2 = nNbr(bandI, T);
            const scalar k2 = kNbr(bandI, T);
            const vector& nf = pp_.faceNormals()[faceI];
            const scalar cosThetaIn = mag(nf & dir);
            const scalar sin2ThetaIn = 1.0 - cosThetaIn*cosThetaIn;

            const scalar C1 = n2*n2 - k2*k2 - n1*n1*sin2ThetaIn;
            const scalar P2 = 0.5*(sqrt(C1*C1 + sqr(2.0*n2*k2)) + C1);
            const scalar Q2 = P2 - C1;

            const scalar P = sqrt(P2);
            const scalar CT = n1*cosThetaIn;
            const scalar C2 = n1*sin2ThetaIn/(cosThetaIn + VSMALL);

            const scalar rhoS = (sqr((CT - P)) + Q2)/(sqr((CT + P)) + Q2);
            const scalar rhoP = (sqr(P - C2) + Q2)/(sqr(P + C2) + Q2);
            
            return 0.5*(rhoS + rhoP);
        }
    }
    else
    {
        if(semiTransparent_)
        {
            return 1.0 - transmissivity_->t(faceI, bandI, dir, T);
        }
        else
        {
            return 1.0 - absorptionEmission_->a(faceI, bandI, dir, T);
        }
    }
}

Foam::tmp<Foam::scalarField>
Foam::radiation::thinFilm::rSpec
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    return (1.0 - fd_)*rho(bandI, dir, T);
}

Foam::scalar Foam::radiation::thinFilm::rSpec
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    return (1.0 - fd_)*rho(faceI, bandI, dir, T);
}

Foam::tmp<Foam::scalarField>
Foam::radiation::thinFilm::rDiff
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    return fd_*rho(bandI, dir, T);
}

Foam::scalar Foam::radiation::thinFilm::rDiff
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    return fd_*rho(faceI, bandI, dir, T);
}

Foam::tmp<Foam::scalarField>
Foam::radiation::thinFilm::deltaf() const
{
    return tmp<scalarField>::New(pp_.size(), deltaf_);
}

bool Foam::radiation::thinFilm::isGrey() const
{
    return absorptionEmission_->isGrey();
}

// ************************************************************************* //
