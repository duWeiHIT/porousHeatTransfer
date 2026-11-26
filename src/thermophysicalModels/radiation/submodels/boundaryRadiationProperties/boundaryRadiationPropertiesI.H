

/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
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

inline Foam::scalar Foam::radiation::boundaryRadiationProperties::faceEmissivity
(
    const label patchi,
    const label facei,
    const label bandi,
    const vector& incomingDirection,
    const scalar T
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return Zero;
    }

    if(faceZoneFlag_[patchi][facei])
    {
        return radZonePropertiesPtrList_[patchi].e
        (
            facei,
            bandi,
            incomingDirection,
            T
        );
    }
    else
    {
        return radBoundaryPropertiesPtrList_[patchi].e
        (
            facei,
            bandi,
            incomingDirection,
            T
        );
    }
}


inline Foam::scalar Foam::radiation::boundaryRadiationProperties::faceAbsorptivity
(
    const label patchi,
    const label facei,
    const label bandi,
    const vector& incomingDirection,
    const scalar T
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return Zero;
    }

    if(faceZoneFlag_[patchi][facei])
    {
        return radZonePropertiesPtrList_[patchi].a
        (
            facei,
            bandi,
            incomingDirection,
            T
        );
    }
    else
    {
        return radBoundaryPropertiesPtrList_[patchi].a
        (
            facei,
            bandi,
            incomingDirection,
            T
        );
    }
}

inline Foam::scalar Foam::radiation::boundaryRadiationProperties::faceTransmissivity
(
    const label patchi,
    const label facei,
    const label bandi,
    const vector& incomingDirection,
    const scalar T
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return Zero;
    }

    if(faceZoneFlag_[patchi][facei])
    {
        return radZonePropertiesPtrList_[patchi].t
        (
            facei,
            bandi,
            incomingDirection,
            T
        );
    }
    else
    {
        return radBoundaryPropertiesPtrList_[patchi].t
        (
            facei,
            bandi,
            incomingDirection,
            T
        );
    }
}

inline Foam::scalar Foam::radiation::boundaryRadiationProperties::faceReflectivity
(
    const label patchi,
    const label facei,
    const label bandi,
    const vector& incomingDirection,
    const scalar T
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return Zero;
    }

    if(faceZoneFlag_[patchi][facei])
    {
        return radZonePropertiesPtrList_[patchi].rho
        (
            facei,
            bandi,
            incomingDirection,
            T
        );
    }
    else
    {
        return radBoundaryPropertiesPtrList_[patchi].rho
        (
            facei,
            bandi,
            incomingDirection,
            T
        );
    }
}

inline Foam::scalar Foam::radiation::boundaryRadiationProperties::faceDiffReflectivity
(
    const label patchi,
    const label facei,
    const label bandi,
    const vector& incomingDirection,
    const scalar T
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return Zero;
    }

    if(faceZoneFlag_[patchi][facei])
    {
        return radZonePropertiesPtrList_[patchi].rDiff
        (
            facei,
            bandi,
            incomingDirection,
            T
        );
    }
    else
    {
        return radBoundaryPropertiesPtrList_[patchi].rDiff
        (
            facei,
            bandi,
            incomingDirection,
            T
        );
    }
}


inline Foam::scalar Foam::radiation::boundaryRadiationProperties::faceSpecReflectivity
(
    const label patchi,
    const label facei,
    const label bandi,
    const vector& incomingDirection,
    scalar T
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return Zero;
    }

    if(faceZoneFlag_[patchi][facei])
    {
        return radZonePropertiesPtrList_[patchi].rSpec
        (
            facei,
            bandi,
            incomingDirection,
            T
        );
    }
    else
    {
        return radBoundaryPropertiesPtrList_[patchi].rSpec
        (
            facei,
            bandi,
            incomingDirection,
            T
        );
    }
}

inline Foam::scalar Foam::radiation::boundaryRadiationProperties::faceDiffFraction
(
    const label patchi,
    const label facei
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return Zero;
    }

    if(faceZoneFlag_[patchi][facei])
    {
        return radZonePropertiesPtrList_[patchi].fd();
    }
    else
    {
        return radBoundaryPropertiesPtrList_[patchi].fd();
    }
}

inline Foam::tmp<Foam::scalarField>
Foam::radiation::boundaryRadiationProperties::filmThickness
(
    const label patchi
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return nullptr;
    }

    tmp<scalarField> tDeltaf =
        radBoundaryPropertiesPtrList_[patchi].deltaf();

    scalarField& deltaf = tDeltaf.ref();

    if(radZonePropertiesPtrList_.set(patchi))
    {
        auto trDeltafFace = 
            radZonePropertiesPtrList_[patchi].deltaf();

        const scalarField& deltafFace = trDeltafFace();

        forAll(faceZoneFlag_[patchi], facei)
        {
            if(faceZoneFlag_[patchi][facei])
                deltaf[facei] = deltafFace[facei];
        }
    }

    return tDeltaf;
}

inline Foam::tmp<Foam::scalarField> 
Foam::radiation::boundaryRadiationProperties::n
(
    const label patchi,
    const label bandi,
    const scalarField* T
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return nullptr;
    }

    tmp<scalarField> tn =
        radBoundaryPropertiesPtrList_[patchi].n
        (
            bandi,
            T
        );

    scalarField& n = tn.ref();

    if(radZonePropertiesPtrList_.set(patchi))
    {
        auto tnface = 
            radZonePropertiesPtrList_[patchi].n
            (
                bandi,
                T
            );
        const scalarField& nface = tnface();

        forAll(faceZoneFlag_[patchi], facei)
        {
            if(faceZoneFlag_[patchi][facei])
                n[facei] = nface[facei];
        }
    }

    return tn;
}

inline Foam::scalar Foam::radiation::boundaryRadiationProperties::n
(
    const label patchi,
    const label facei,
    const label bandi,
    const scalar T
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return Zero;
    }

    if(faceZoneFlag_[patchi][facei])
    {
        return radZonePropertiesPtrList_[patchi].n
        (
            bandi,
            T
        );
    }
    else
    {
        return radBoundaryPropertiesPtrList_[patchi].n
        (
            bandi,
            T
        );
    }
}

inline Foam::tmp<Foam::scalarField> 
Foam::radiation::boundaryRadiationProperties::nNbr
(
    const label patchi,
    const label bandi,
    const scalarField* T
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return nullptr;
    }


    tmp<scalarField> tnNbr =
        radBoundaryPropertiesPtrList_[patchi].nNbr
        (
            bandi,
            T
        );

    scalarField& nNbr = tnNbr.ref();

    if(radZonePropertiesPtrList_.set(patchi))
    {
        auto tnNbrface = 
            radZonePropertiesPtrList_[patchi].nNbr
            (
                bandi,
                T
            );
        const scalarField& nNbrface = tnNbrface();

        forAll(faceZoneFlag_[patchi], facei)
        {
            if(faceZoneFlag_[patchi][facei])
                nNbr[facei] = nNbrface[facei];
        }
    }

    return tnNbr;
}

inline Foam::scalar Foam::radiation::boundaryRadiationProperties::nNbr
(
    const label patchi,
    const label facei,
    const label bandi,
    const scalar T
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return Zero;
    }

    if(faceZoneFlag_[patchi][facei])
    {
        return radZonePropertiesPtrList_[patchi].nNbr
        (
            bandi,
            T
        );
    }
    else
    {
        return radBoundaryPropertiesPtrList_[patchi].nNbr
        (
            bandi,
            T
        );
    }
}


inline Foam::tmp<Foam::scalarField> 
Foam::radiation::boundaryRadiationProperties::k
(
    const label patchi,
    const label bandi,
    const scalarField* T
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return nullptr;
    }

    tmp<scalarField> tk =
        radBoundaryPropertiesPtrList_[patchi].k
        (
            bandi,
            T
        );

    scalarField& k = tk.ref();

    if(radZonePropertiesPtrList_.set(patchi))
    {
        auto tkface = 
            radZonePropertiesPtrList_[patchi].k
            (
                bandi,
                T
            );
        const scalarField& kface = tkface();

        forAll(faceZoneFlag_[patchi], facei)
        {
            if(faceZoneFlag_[patchi][facei])
                k[facei] = kface[facei];
        }
    }

    return tk;
}

inline Foam::scalar Foam::radiation::boundaryRadiationProperties::k
(
    const label patchi,
    const label facei,
    const label bandi,
    const scalar T
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return Zero;
    }

    if(faceZoneFlag_[patchi][facei])
    {
        return radZonePropertiesPtrList_[patchi].k
        (
            bandi,
            T
        );
    }
    else
    {
        return radBoundaryPropertiesPtrList_[patchi].k
        (
            bandi,
            T
        );
    }
}

inline Foam::tmp<Foam::scalarField> 
Foam::radiation::boundaryRadiationProperties::kNbr
(
    const label patchi,
    const label bandi,
    const scalarField* T
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return nullptr;
    }

    tmp<scalarField> tkNbr =
        radBoundaryPropertiesPtrList_[patchi].kNbr
        (
            bandi,
            T
        );

    scalarField& kNbr = tkNbr.ref();

    if(radZonePropertiesPtrList_.set(patchi))
    {
        auto tkNbrface = 
            radZonePropertiesPtrList_[patchi].kNbr
            (
                bandi,
                T
            );

        const scalarField& kNbrface = tkNbrface();

        forAll(faceZoneFlag_[patchi], facei)
        {
            if(faceZoneFlag_[patchi][facei])
                kNbr[facei] = kNbrface[facei];
        }
    }

    return tkNbr;
}

inline Foam::scalar Foam::radiation::boundaryRadiationProperties::kNbr
(
    const label patchi,
    const label facei,
    const label bandi,
    const scalar T
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return Zero;
    }

    if(faceZoneFlag_[patchi][facei])
    {
        return radZonePropertiesPtrList_[patchi].kNbr
        (
            bandi,
            T
        );
    }
    else
    {
        return radBoundaryPropertiesPtrList_[patchi].kNbr
        (
            bandi,
            T
        );
    }
}

inline Foam::scalar Foam::radiation::boundaryRadiationProperties::faceSpecReflectivity
(
    const label patchi,
    const label facei,
    const scalar n1,
    const scalar n2,
    const vector& incomingDirection
) const
{
    if(!radBoundaryPropertiesPtrList_.set(patchi))
    {
        FatalErrorInFunction
        << "Patch : " << mesh().boundaryMesh()[patchi].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

        return Zero;
    }

    const boundaryRadiationPropertiesPatch& bp = radBoundaryPropertiesPtrList_[patchi];
    const polyPatch& pp = mesh().boundaryMesh()[patchi];
    const scalar fd = bp.fd();
    
    if(!bp.diffuse())
    {
        //-Calculate reflectivity from electromagnetic theory
        // Eq.(2-96) in Modest M.F. and Mazumder S. Radiative Heat Transfer, 4th ed., 2022.
        const vector& nf = pp.faceNormals()[facei];
        const scalar cosThetaIn = mag(nf & incomingDirection);
        const scalar sinThetaIn = sqrt(1.0 - cosThetaIn*cosThetaIn);
        const scalar sinThetaOut = sinThetaIn*n1/n2;
        if(sinThetaOut >= 1)
        {
            //- Total internal reflection
            return (1.0 - fd);
        }
        const scalar cosThetaOut = Foam::sqrt(1.0 - sinThetaOut*sinThetaOut);
        const scalar S1 = n1*cosThetaOut - n2*cosThetaIn;
        const scalar S2 = n1*cosThetaOut + n2*cosThetaIn;
        const scalar P1 = n1*cosThetaIn - n2*cosThetaOut;
        const scalar P2 = n1*cosThetaIn + n2*cosThetaOut;
        
        return 0.5*(1.0 - fd)*(Foam::sqr(S1/S2) + Foam::sqr(P1/P2));
    }

    return 0.0;
}


// ************************************************************************* //