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
    Base class for radiation scattering

\*---------------------------------------------------------------------------*/

#ifndef scatterFunction_H
#define scatterFunction_H

#include "dictionary.H"
#include "runTimeSelectionTables.H"
#include "fvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace radiation
{

/*---------------------------------------------------------------------------*\
                        Class scatterFunction Declaration
\*---------------------------------------------------------------------------*/

class scatterFunction
{

protected:

    // Protected data
        const dictionary dict_;
        
        //- Reference to the fvMesh
        const fvMesh& mesh_;

public:

    //- Runtime type information
    TypeName("scatterFunction");

    // Declare runtime constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            scatterFunction,
            dictionary,
            (
                const dictionary& dict,
                const fvMesh& mesh
            ),
            (dict, mesh)
        );

    // Constructors

        //- Construct from components
        scatterFunction(const dictionary& dict, const fvMesh& mesh);


    // Selector

        static autoPtr<scatterFunction> New
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


       //- Destructor
       virtual ~scatterFunction() = default;

       // Member Functions
        
        //- Return linear coefficient part of phase function
        virtual scalar a() const = 0;
        
        //- Return scatter phase function according to 
        // the angle between incident and outside direction
        virtual scalar phaseFunction(scalar cosZeta) const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace radiation
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
