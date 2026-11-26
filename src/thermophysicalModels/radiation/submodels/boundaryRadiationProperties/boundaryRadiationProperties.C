/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2022 OpenCFD Ltd.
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

#include "boundaryRadiationProperties.H"
#include "radiationModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(boundaryRadiationProperties, 0);
    }
}


// * * * * * * * * * * * * * * * * Constructors * * * * * * * * * * * * * * //

Foam::radiation::boundaryRadiationProperties::boundaryRadiationProperties
(
    const fvMesh& mesh
)
:
    MeshObject_type(mesh),

    radBoundaryPropertiesPtrList_(mesh.boundary().size()),
    radZonePropertiesPtrList_(mesh.boundary().size()),
    faceZoneFlag_(mesh.boundary().size()),
    patchFaceTypes_(mesh.boundary().size())
{    
    IOobject boundaryIO
    (
        boundaryRadiationProperties::typeName,
        mesh.time().constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        IOobject::NO_REGISTER
    );

    if (boundaryIO.typeHeaderOk<IOdictionary>(true))
    {
        IOdictionary radiationDict
        (
            IOobject
            (
                radiationModel::radiationDict_,
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            )
        );

        label nBands = radiationDict.getOrDefault<label>("nBands", 1);

        // Load in dictionary
        const IOdictionary radiationBCDict(boundaryIO);

        wallAbsorptionEmissionModel::nBands = nBands;
        wallTransmissivityModel::nBands = nBands;

        //dw::Modify   

        // Match patches
        const auto& pbm = mesh.boundaryMesh();
        for (const auto& pp : pbm)
        {
            const label patchi = pp.index();

            // Allow wildcard matches
            const auto* eptr =
                radiationBCDict.findEntry(pp.name(), keyType::REGEX);

            if (eptr && eptr->isDict())
            {
                const dictionary& dict = eptr->dict();
                radBoundaryPropertiesPtrList_.set
                (
                    patchi,
                    boundaryRadiationPropertiesPatch::New(dict, pp)
                );
                    
                //- Default is diffuse opaque
                patchFaceTypes_[patchi].resize(pp.size(), 0);

                faceZoneFlag_[patchi].resize(pp.size(), false);
                    
                //- Set the patch face type
                if(
                    radBoundaryPropertiesPtrList_[patchi].type() == "opaque"
                    || radBoundaryPropertiesPtrList_[patchi].type() == "opaqueReflective"
                )
                {
                    if(radBoundaryPropertiesPtrList_[patchi].diffuse())
                    {
                        patchFaceTypes_[patchi] = 0;
                    }
                    else
                    {
                        patchFaceTypes_[patchi] = 1;
                    }
                }
                else if(radBoundaryPropertiesPtrList_[patchi].type() == "semiTransparent")
                {
                    if(radBoundaryPropertiesPtrList_[patchi].diffuse())
                    {
                        patchFaceTypes_[patchi] = 2;
                    }
                    else
                    {
                        patchFaceTypes_[patchi] = 3;
                    }
                }
                else if(radBoundaryPropertiesPtrList_[patchi].type() == "thinFilm")
                {
                    FatalErrorInFunction<<"In boundary: "<<pp.name()<<nl
                    <<"thinFilm can not be used as boundary radiation prpperties"<<nl
                    <<"Please specific the thinFilm type in faceZone"<<nl
                    <<abort(FatalError);
                    // patchFaceTypes_[patchi] = 4;
                }

                if(dict.found("faceZone"))
                {
                    const dictionary& faceZoneDict = dict.subDict("faceZone");

                    word zoneName = faceZoneDict.get<word>("zoneName");

                    label zoneID = mesh.faceZones().findZoneID(zoneName);

                    if (zoneID == -1)
                    {
                        WarningInFunction
                            << "Cannot find faceZone " << zoneName << endl
                            << "Valid faceZone are " << mesh.faceZones().names()
                            << endl;
                    }
                    else
                    {
                        const auto& fz =  mesh.faceZones()[zoneID];

                        if(fz.size() > pp.size())
                        {
                            FatalErrorInFunction<<"The size of face zone: "<<zoneName
                                <<" is large than the patch: "<<pp.name()<<nl
                                <<zoneName<<" size: "<<fz.size()<<" "<<pp.name()<<" size: "<<pp.size()
                                <<abort(FatalError);
                        }

                        for(const label& facei:fz)
                        {
                            const label localFacei = facei - pp.start();
                            faceZoneFlag_[patchi][localFacei] = true;
                        }

                        radZonePropertiesPtrList_.set
                        (
                            patchi,
                            boundaryRadiationPropertiesPatch::New
                            (
                                faceZoneDict,
                                pp
                            )
                        );

                        //- Set face zone type
                        if(
                            radZonePropertiesPtrList_[patchi].type() == "opaque"
                            || radZonePropertiesPtrList_[patchi].type() == "opaqueReflective"
                        )
                        {
                            if(radZonePropertiesPtrList_[patchi].diffuse())
                            {
                                for(const label& facei:fz)
                                {
                                    const label localFacei = facei - pp.start();
                                    patchFaceTypes_[patchi][localFacei] = 0;
                                }
                            }
                            else
                            {
                                for(const label& facei:fz)
                                {
                                    const label localFacei = facei - pp.start();
                                    patchFaceTypes_[patchi][localFacei] = 1;
                                }
                            }
                        }
                        else if(radZonePropertiesPtrList_[patchi].type() == "semiTransparent")
                        {
                            if(radZonePropertiesPtrList_[patchi].diffuse())
                            {
                                for(const label& facei:fz)
                                {
                                    const label localFacei = facei - pp.start();
                                    patchFaceTypes_[patchi][localFacei] = 2;
                                }
                            }
                            else        
                            {
                                for(const label& facei:fz)
                                {
                                    const label localFacei = facei - pp.start();
                                    patchFaceTypes_[patchi][localFacei] = 3;
                                }
                            }
                        }
                        else if(radZonePropertiesPtrList_[patchi].type() == "thinFilm")
                        {
                            for(const label& facei:fz)
                            {
                                const label localFacei = facei - pp.start();
                                patchFaceTypes_[patchi][localFacei] += 4;
                            }
                        }
                    }
                }
            }
        }
    }
    else
    {
        FatalErrorInFunction
            <<"Can not find file: "
            <<boundaryRadiationProperties::typeName
            <<"in directory: "<<nl
            <<mesh.time().constant()
            <<abort(FatalError);
    }
}


// * * * * * * * * * * * * * * * Member Functions * * * * * * * * * * * * *  //

Foam::tmp<Foam::scalarField>
Foam::radiation::boundaryRadiationProperties::emissivity
(
    const label patchi,
    const label bandi,
    const vectorField* incomingDirection,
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


    tmp<scalarField> te = 
        radBoundaryPropertiesPtrList_[patchi].e
        (
            bandi,
            incomingDirection,
            T
        );

    scalarField& e = te.ref();

    if(radZonePropertiesPtrList_.set(patchi))
    {
        auto teFace = 
            radZonePropertiesPtrList_[patchi].e
            (
                bandi,
                incomingDirection,
                T
            );
        const scalarField& eFace = teFace();

        forAll(faceZoneFlag_[patchi], facei)
        {
            e[facei] = eFace[facei];
        }
    }

    return te;
}


Foam::tmp<Foam::scalarField>
Foam::radiation::boundaryRadiationProperties::absorptivity
(
    const label patchi,
    const label bandi,
    const vectorField* incomingDirection,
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


    tmp<scalarField> ta =
        radBoundaryPropertiesPtrList_[patchi].a
        (
            bandi,
            incomingDirection,
            T
        );

    scalarField& a = ta.ref();

    if(radZonePropertiesPtrList_.set(patchi))
    {
        auto taFace = 
            radZonePropertiesPtrList_[patchi].a
            (
                bandi,
                incomingDirection,
                T
            );

        const scalarField& aFace = taFace();

        forAll(faceZoneFlag_[patchi], facei)
        {
            if(faceZoneFlag_[patchi][facei])
                a[facei] = aFace[facei];
        }
    }

    return ta;
}


Foam::tmp<Foam::scalarField>
Foam::radiation::boundaryRadiationProperties::transmissivity
(
    const label patchi,
    const label bandi,
    const vectorField* incomingDirection,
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


    tmp<scalarField> ttau =
        radBoundaryPropertiesPtrList_[patchi].t
        (
            bandi,
            incomingDirection,
            T
        );

    scalarField& tau = ttau.ref();

    if(radZonePropertiesPtrList_.set(patchi))
    {
        auto tTauFace = 
            radZonePropertiesPtrList_[patchi].t
            (
                bandi,
                incomingDirection,
                T
            );
        
        const scalarField& tauFace = tTauFace();

        forAll(faceZoneFlag_[patchi], facei)
        {
            if(faceZoneFlag_[patchi][facei])
                tau[facei] = tauFace[facei];
        }
    }

    return ttau;
}

Foam::tmp<Foam::scalarField>
Foam::radiation::boundaryRadiationProperties::reflectivity
(
    const label patchi,
    const label bandi,
    const vectorField* incomingDirection,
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


    tmp<scalarField> trho =
        radBoundaryPropertiesPtrList_[patchi].rho
        (
            bandi,
            incomingDirection,
            T
        );

    scalarField& rho = trho.ref();

    if(radZonePropertiesPtrList_.set(patchi))
    {
        auto tRhoFace = 
            radZonePropertiesPtrList_[patchi].rho
            (
                bandi,
                incomingDirection,
                T
            );
        
        const scalarField& rhoFace = tRhoFace();

        forAll(faceZoneFlag_[patchi], facei)
        {
            if(faceZoneFlag_[patchi][facei])
                rho[facei] = rhoFace[facei];
        }
    }

    return trho;
}


Foam::tmp<Foam::scalarField>
Foam::radiation::boundaryRadiationProperties::zoneTransmissivity
(
    const label zonei,
    const labelUList& faceIDs,
    const label bandi,
    const vector& incomingDirection,
    const scalar T
) const
{
    if (radZonePropertiesPtrList_.set(zonei))
    {
        auto tfld = tmp<scalarField>::New(faceIDs.size());
        auto& fld = tfld.ref();
        forAll(fld, i)
        {
            fld[i] = radZonePropertiesPtrList_[zonei].t
            (
                faceIDs[i],
                bandi,
                incomingDirection,
                T
            );
        }
        return tfld;
    }

    FatalErrorInFunction
        << "Zone : " << mesh().faceZones()[zonei].name()
        << " is not found in the boundaryRadiationProperties. "
        << "Please add it"
        << exit(FatalError);

    return nullptr;
}


Foam::tmp<Foam::scalarField>
Foam::radiation::boundaryRadiationProperties::diffReflectivity
(
    const label patchi,
    const label bandi,
    const vectorField* incomingDirection,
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

    tmp<scalarField> trDiff =
        radBoundaryPropertiesPtrList_[patchi].rDiff
        (
            bandi,
            incomingDirection,
            T
        );

    scalarField& rDiff = trDiff.ref();

    if(radZonePropertiesPtrList_.set(patchi))
    {
        auto trDiffFace = 
            radZonePropertiesPtrList_[patchi].rDiff
            (
                bandi,
                incomingDirection,
                T
            );
        const scalarField& rDiffFace = trDiffFace();

        forAll(faceZoneFlag_[patchi], facei)
        {
            if(faceZoneFlag_[patchi][facei])
                rDiff[facei] = rDiffFace[facei];
        }
    }

    return rDiff;
}

Foam::tmp<Foam::scalarField>
Foam::radiation::boundaryRadiationProperties::specReflectivity
(
    const label patchi,
    const label bandi,
    const vectorField* incomingDirection,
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


    tmp<scalarField> trSpec =
        radBoundaryPropertiesPtrList_[patchi].rSpec
        (
            bandi,
            incomingDirection,
            T
        );

    scalarField& rSpec = trSpec.ref();

    if(radZonePropertiesPtrList_.set(patchi))
    {
        auto trSpecFace = 
            radZonePropertiesPtrList_[patchi].rSpec
            (
                bandi,
                incomingDirection,
                T
            );
        const scalarField& rSpecFace = trSpecFace();

        forAll(faceZoneFlag_[patchi], facei)
        {
            if(faceZoneFlag_[patchi][facei])
                rSpec[facei] = rSpecFace[facei];
        }
    }

    return trSpec;
}

Foam::tmp<Foam::scalarField>
Foam::radiation::boundaryRadiationProperties::specReflectivity
(
    const label patchi,
    const scalarField& n1,
    const scalarField& n2,
    const vectorField* incomingDirection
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

    const boundaryRadiationPropertiesPatch& bp = radBoundaryPropertiesPtrList_[patchi];
    const polyPatch& pp = mesh().boundaryMesh()[patchi];
    const scalar fd = bp.fd();
    tmp<scalarField> trho
    (
        new scalarField(pp.size(),0.0)
    );

    scalarField& rho = trho.ref();
    

    //-Calculate reflectivity from electromagnetic theory
    if(!bp.diffuse())
    {
        const vectorField& nf = pp.faceNormals();
        const vectorField* rayDir = &nf;
        if(incomingDirection)
        {
            rayDir = incomingDirection;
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
                rho[i] *= 1.0 - fd;
            }
        }
    }

    return trho;
}

// ************************************************************************* //
