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
    Foam::radiation::semiTransparent

Description
    Radiation boundary model for semi-transparent walls. The flag 'diffuse' 
    is used to identify whether the wall is diffused. For diffuse = false, 
    the fraction fd is used to mixuture the full diffuse wall (fd = 1) 
    to full specular wall (fd = 0).

    rho_s = (1 - fd)*(rhos)
    rho_d = fd*(1.0 - taud);
    tau = (1- fd)*(1 - rhos) + fd*taud;

    rho_s   | specular reflectivity.
    rho_d   | diffuse reflectivity.
    tau     | transmissivity
    rhos    | wall specular reflectivity calculated by electromagnetic theory.
    taud    | wall diffuse transmissivity specific by wallTransmissivityModel.
    fd      | diffuse reflectivity fraction.

Usage
    \verbatim

        type        semiTransparent;

        diffuse     true; (optional, default is true)

        fd          0.0; (required for diffuse = false)

        wallTransmissivityModel
        {
            type            multiBandTransmissivity;
            transmissivity  (0.3 0.7);
        };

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
                      Class semiTransparent Declaration
\*---------------------------------------------------------------------------*/

class semiTransparent
:
    public boundaryRadiationPropertiesPatch
{

public:

    //- Runtime type information
    TypeName("semiTransparent");

    // Constructors

        //- Construct from components
        semiTransparent(const dictionary& dict, const polyPatch& pp);


    //- Destructor
    virtual ~semiTransparent() = default;


    // Member Functions

        //- Return emissivity
        virtual tmp<scalarField> e
        (
            const label bandI,
            const vectorField* incomingDirection,
            const scalarField* T
        ) const;

        //- Return emissivity on face
        virtual scalar e
        (
            const label faceI,
            const label bandI,
            const vector& dir,
            const scalar T
        ) const;

        //- Return absorptivity on patch
        virtual tmp<scalarField> a
        (
            const label bandI,
            const vectorField* incomingDirection,
            const scalarField* T
        ) const;

        //- Return absorptivity on face
        virtual scalar a
        (
            const label faceI,
            const label bandI,
            const vector& dir,
            const scalar T
        ) const;

        //- Return transmissivity on patch
        virtual tmp<scalarField> t
        (
            const label bandI,
            const vectorField* incomingDirection,
            const scalarField* T
        ) const;

        //- Return transmissivity on face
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
            const label bandI = 0,
            const vectorField* incomingDirection = nullptr,
            const scalarField* T = nullptr
        ) const;

        //- Return reflectivity on face
        virtual scalar rho
        (
            const label faceI,
            const label bandI,
            const vector& dir,
            const scalar T
        ) const;

        //- Return specular reflectivity on patch
        virtual tmp<scalarField> rSpec
        (
            const label bandI,
            const vectorField* incomingDirection,
            const scalarField* T
        ) const;

        //- Return specular reflectivity on face
        virtual scalar rSpec
        (
            const label faceI,
            const label bandI,
            const vector& dir,
            const scalar T
        ) const;

        //- Return diffusive reflectivity on patch
        virtual tmp<scalarField> rDiff
        (
            const label bandI,
            const vectorField* incomingDirection ,
            const scalarField* T
        ) const;

        //- Return diffusive reflectivity on face
        virtual scalar rDiff
        (
            const label faceI,
            const label bandI,
            const vector& dir,
            const scalar T
        ) const;

        //- Is Grey
        virtual bool isGrey() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace radiation
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
