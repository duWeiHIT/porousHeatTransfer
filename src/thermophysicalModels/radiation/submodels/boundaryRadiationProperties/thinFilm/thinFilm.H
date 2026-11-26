/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2018 OpenCFD Ltd.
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
    Foam::radiation::thinFilm

Description
    Radiation boundary model for thin film walls. It requires to specify 
    a wallAbsorptionEmissionModel. The flag 'diffuse' is used to
    identify whether the interface of film-wall is diffused. 
    The fraction fd is used to mixuture the full diffuse wall (fd = 1) 
    to full specular wall (fd = 0). The interface of gas-film is assume 
    full specular reflection, and the reflection characteristic of the 
    interface of film-wall is controled by fd. 

Usage
    \verbatim
    patch_name
    {
        type        thinFilm;

        diffuse     false; (optional, default is true)

        fd          0.0; (required for diffuse = false)

        band_0
        {
            n    1.0; // Function Type, refractive index for this side medium in band 0
            k    0.0; // Function Type, absorptive index for this side medium in band 0
            nNbr  1.5; // Function Type, refractive index for neighbour side medium in band 0
                        // requird for diffuse = false
            kNbr  3.0; // Function Type, absorptive index for this neighbour medium in band 0
        } 
        
        band_1
        {
            n    1.0; // Function Type, refractive index for this side medium in band 1
            k    0.0; // Function Type, absorptive index for this side medium in band 1
            nNbr  1.5; // Function Type, refractive index for neighbour side medium in band 1
            kNbr  3.0; // Function Type, absorptive index for this neighbour medium in band 1
        }

        wallAbsorptionEmissionModel
        {
            type            multiBandAbsorption;
            absorptivity  (0.3 0.7);
            emissivity    (0.3 0.7);
        };
    }
    \endverbatim

\*---------------------------------------------------------------------------*/

#ifndef semiTransparentSpecular_H
#define semiTransparentSpecular_H

#include "boundaryRadiationPropertiesPatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace radiation
{

/*---------------------------------------------------------------------------*\
                      Class thinFilm Declaration
\*---------------------------------------------------------------------------*/

class thinFilm
:
    public boundaryRadiationPropertiesPatch
{

    bool semiTransparent_;
    
    scalar deltaf_;

public:

    //- Runtime type information
    TypeName("thinFilm");

    // Constructors

        //- Construct from components
        thinFilm(const dictionary& dict, const polyPatch& pp);


    //- Destructor
    virtual ~thinFilm() = default;


    // Member Functions

        //- Return emissivity on solid solid side patch
        virtual tmp<scalarField> e
        (
            const label bandI,
            const vectorField* incomingDirection,
            const scalarField* T
        ) const;

        //- Return emissivity of thin film face
        virtual scalar e
        (
            const label faceI,
            const label bandI,
            const vector& dir,
            const scalar T
        ) const;

        //- Return absorptivity on solid solid side patch
        virtual tmp<scalarField> a
        (
            const label bandI,
            const vectorField* incomingDirection,
            const scalarField* T
        ) const;

        //- Return absorptivity on solid side patch face
        virtual scalar a
        (
            const label faceI,
            const label bandI,
            const vector& dir,
            const scalar T
        ) const;

        //- Return transmissivity of thin film patch (film side to void side)
        virtual tmp<scalarField> t
        (
            const label bandI,
            const vectorField* incomingDirection,
            const scalarField* T
        ) const;

        //- Return transmissivity of thin film patch face (film side to void side)
        virtual scalar t
        (
            const label faceI,
            const label bandI,
            const vector& dir,
            const scalar T
        ) const;

        //- Return reflectivity on patch
        virtual tmp<scalarField> rho
        (
            const label bandI,
            const vectorField* incomingDirection,
            const scalarField* T
        ) const;

        //- Return reflectivity on face
        virtual scalar rho
        (
            const label faceI,
            const label bandI,
            const vector& dir,
            const scalar T
        ) const;

        //- Return specular reflectivity of solid side patch
        virtual tmp<scalarField> rSpec
        (
            const label bandI,
            const vectorField* incomingDirection,
            const scalarField* T
        ) const;

        //- Return specular reflectivity of solid side patch face
        virtual scalar rSpec
        (
            const label faceI,
            const label bandI,
            const vector& dir,
            const scalar T
        ) const;

        //- Return diffusive reflectivity of solid side patch face
        virtual tmp<scalarField> rDiff
        (
            const label bandI,
            const vectorField* incomingDirection ,
            const scalarField* T
        ) const;

        //- Return diffusive reflectivity of thin film patch face
        virtual scalar rDiff
        (
            const label faceI,
            const label bandI,
            const vector& dir,
            const scalar T
        ) const;

        //-Return film thickness
        virtual tmp<scalarField> deltaf() const;

        //- Is Grey
        virtual bool isGrey() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace radiation
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
