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

Class
    Foam::radiation::boundaryRadiationProperties

Description
    Boundary radiation properties holder

SourceFiles
    boundaryRadiationProperties.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_boundaryRadiationProperties_H
#define Foam_boundaryRadiationProperties_H

#include "MeshObject.H"
#include "boundaryRadiationPropertiesPatch.H"
#include "boolList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
class fvMesh;

namespace radiation
{

/*---------------------------------------------------------------------------*\
                 Class boundaryRadiationProperties Declaration
\*---------------------------------------------------------------------------*/

class boundaryRadiationProperties
:
    public MeshObject
    <
        fvMesh,
        GeometricMeshObject,
        boundaryRadiationProperties
    >
{
    // Private Typedefs

        typedef MeshObject
        <
            fvMesh,
            GeometricMeshObject,
            boundaryRadiationProperties
        > MeshObject_type;


    // Private Data

        //- Per patch the boundaryRadiationProperties
        PtrList<boundaryRadiationPropertiesPatch>
            radBoundaryPropertiesPtrList_;

        //- Per (face)zone the boundaryRadiationProperties
        PtrList<boundaryRadiationPropertiesPatch>
            radZonePropertiesPtrList_;

        //dw::Add
        //- Face zone activation flags for each patch
        boolListList  faceZoneFlag_;
        
        //- Patch types
        //- 0 for opaque diffuse
        //- 1 for opaque specular
        //- 2 for semi-transparent diffuse
        //- 3 for semi-transparent specular
        //- 4 for film BC
        labelListList   patchFaceTypes_;
        //dw::End


public:

    // Declare name of the class and its debug switch
    TypeName("boundaryRadiationProperties");


    // Constructors

        //- Construct given fvMesh
        explicit boundaryRadiationProperties(const fvMesh& mesh);


    // Member Functions

        //dw::Add
        const labelListList& patchFaceTypes() const
        {
            return patchFaceTypes_;
        }

        const boolListList& faceZoneFlags() const
        {
            return faceZoneFlag_;
        }
        //dw::End

        //- Return identifiers of face zones activated for boundary radiation
        const labelList faceZoneIds() const
        {
            DynamicList<label> ncZones;

            forAll(radZonePropertiesPtrList_, i)
            {
                if (radZonePropertiesPtrList_.test(i))
                {
                    ncZones.append(i);
                }
            }

            return ncZones;
        }

        //- Access boundary emissivity on patch
        tmp<scalarField> emissivity
        (
            const label patchi,
            const label bandI = 0,
            const vectorField* incomingDirection = nullptr,
            const scalarField* T = nullptr
        ) const;

        //- Access boundary emissivity on face
        inline scalar faceEmissivity
        (
            const label patchi,
            const label facei,
            const label bandI = 0,
            const vector& incomingDirection = Zero,
            const scalar T = 300
        ) const;

        //- Access boundary absorptivity on patch
        tmp<scalarField> absorptivity
        (
            const label patchi,
            const label bandI = 0,
            const vectorField* incomingDirection = nullptr,
            const scalarField* T = nullptr
        ) const;

        //- Access boundary absorptivity on face
        inline scalar faceAbsorptivity
        (
            const label patchi,
            const label facei,
            const label bandI = 0,
            const vector& incomingDirection = Zero,
            const scalar T = 300
        ) const;

        //- Access boundary transmissivity on patch
        tmp<scalarField> transmissivity
        (
            const label patchi,
            const label bandI = 0,
            const vectorField* incomingDirection = nullptr,
            const scalarField* T = nullptr
        ) const;

        //- Access boundary transmissivity on face
        inline scalar faceTransmissivity
        (
            const label patchi,
            const label facei,
            const label bandI = 0,
            const vector& incomingDirection = Zero,
            const scalar T = 300
        ) const;

        //- Access boundary specular reflectivity on patch
        tmp<scalarField> reflectivity
        (
            const label patchi,
            const label bandI = 0,
            const vectorField* incomingDirection = nullptr,
            const scalarField* T = nullptr
        ) const;

        //- Access boundary specular reflectivity on face
        inline scalar faceReflectivity
        (
            const label patchi,
            const label facei,
            const label bandI = 0,
            const vector& incomingDirection = Zero,
            const scalar T = 300
        ) const;

        // Specialisations for faceZones

            //- Access transmissivity on set of (internal) faces. Zone name only
            //  used to lookup the properties in boundaryRadiationProperties
            tmp<scalarField> zoneTransmissivity
            (
                const label zoneI,
                const labelUList& faceIDs,  // internal faces
                const label bandI = 0,
                const vector& incomingDirection = Zero,
                const scalar T = 300
            ) const;


        //- Access boundary diffuse reflectivity on patch
        tmp<scalarField> diffReflectivity
        (
            const label patchi,
            const label bandI = 0,
            const vectorField* incomingDirection = nullptr,
            const scalarField* T = nullptr
        ) const;

        //- Access boundary diffuse reflectivity on face
        inline scalar faceDiffReflectivity
        (
            const label patchi,
            const label facei,
            const label bandI = 0,
            const vector& incomingDirection = Zero,
            const scalar T = 300
        ) const;

        //- Access boundary specular reflectivity on patch
        tmp<scalarField> specReflectivity
        (
            const label patchi,
            const label bandI = 0,
            const vectorField* incomingDirection = nullptr,
            const scalarField* T = nullptr
        ) const;

        //- Access boundary specular reflectivity on face
        inline scalar faceSpecReflectivity
        (
            const label patchi,
            const label facei,
            const label bandI = 0,
            const vector& incomingDirection = Zero,
            const scalar T = 300
        ) const;

        //dw::Add
        inline scalar faceDiffFraction
        (
            const label patchi,
            const label facei
        ) const;

        inline tmp<scalarField> filmThickness(const label patchi) const;

        inline tmp<scalarField> n
        (
            const label patchi,
            const label bandI = 0,
            const scalarField* T = nullptr
        ) const;

        inline scalar n
        (
            const label patchi,
            const label facei,
            const label bandI = 0,
            const scalar T = 300
        ) const;

        inline tmp<scalarField> nNbr
        (
            const label patchi,
            const label bandI = 0,
            const scalarField* T = nullptr
        ) const;

        inline scalar nNbr
        (
            const label patchi,
            const label facei,
            const label bandI = 0,
            const scalar T = 300
        ) const;

        inline tmp<scalarField> k
        (
            const label patchi,
            const label bandI = 0,
            const scalarField* T = nullptr
        ) const;

        inline scalar k
        (
            const label patchi,
            const label facei,
            const label bandI = 0,
            const scalar T = 300
        ) const;

        inline tmp<scalarField> kNbr
        (
            const label patchi,
            const label bandI = 0,
            const scalarField* T = nullptr
        ) const;

        inline scalar kNbr
        (
            const label patchi,
            const label facei,
            const label bandI = 0,
            const scalar T = 300
        ) const;
    
    // Tools for semi-transparent BC
        //- Access boundary specular reflectivity on patch
        tmp<scalarField> specReflectivity
        (
            const label patchi,
            const scalarField& n1,
            const scalarField& n2,
            const vectorField* incomingDirection = nullptr
        ) const;

        //- Access boundary specular reflectivity on face
        inline scalar faceSpecReflectivity
        (
            const label patchi,
            const label facei,
            const scalar n1,
            const scalar n2,
            const vector& incomingDirection = Zero
        ) const;
        //dw::End


    //- Destructor
    ~boundaryRadiationProperties() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "boundaryRadiationPropertiesI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace radiation
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


#endif

// ************************************************************************* //
