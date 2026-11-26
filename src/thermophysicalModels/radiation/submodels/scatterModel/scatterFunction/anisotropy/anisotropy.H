/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2015 OpenFOAM Foundation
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
    Foam::radiation::scatterFunction

Description
    third order scatter phase function

\*---------------------------------------------------------------------------*/

#ifndef Anisotropy_H
#define Anisotropy_H


#include "scatterFunction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace radiation
{

/*---------------------------------------------------------------------------*\
                        Class scatterFunction Declaration
\*---------------------------------------------------------------------------*/

class anisotropy
:
    public scatterFunction
{
        //- The coefficient of linear scatting term
        scalar a_;
        //- The coefficient of the second-order scattering term
        scalar b_;
        //- The coefficient of the third-order scattering term
        scalar c_;

public:

        //- Runtime type information
        TypeName("anisotropy");

    // Constructors

        //- Construct from components
        anisotropy(const dictionary& dict, const fvMesh& mesh);

       // Member Functions
        
        //- Return scatter phase function according to 
        // the angle between incident and outside direction
        virtual scalar phaseFunction(scalar cosZeta) const;
        
        //- Return linear coefficient part of phase function
        virtual scalar a() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace radiation
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //