/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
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

#include "anisotropy.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(anisotropy, 0);

        addToRunTimeSelectionTable
        (
            scatterFunction,
            anisotropy,
            dictionary
        );
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::anisotropy::anisotropy
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    scatterFunction(dict, mesh),
    a_(dict.get<scalar>("A1")),
    b_(dict.getOrDefault<scalar>("A2", 0.0)),
    c_(dict.getOrDefault<scalar>("A3", 0.0))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::radiation::anisotropy::phaseFunction(scalar cosZeta) const
{   
    scalar Phi = 1.0 + a_*cosZeta
                + 1.0/2.0*b_*(5.0*cosZeta*cosZeta - 3.0*cosZeta)
                + 1.0/8.0*c_*(63*Foam::pow5(cosZeta)- 70*Foam::pow3(cosZeta) + 15*cosZeta);
    
    return Phi;
}

Foam::scalar Foam::radiation::anisotropy::a() const
{
    return a_;
}


// ************************************************************************* //
