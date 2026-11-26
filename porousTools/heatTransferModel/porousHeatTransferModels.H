/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2012-2014 OpenFOAM Foundation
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
    Foam::porousHeatTransferModels

Description
    List container for heat transfer models

SourceFiles
    porousHeatTransferModels.C

\*---------------------------------------------------------------------------*/

#ifndef heatTransferModelList_H
#define heatTransferModelList_H

#include "fvMesh.H"
#include "dictionary.H"
#include "fvMatricesFwd.H"
#include "porousHeatTransferModel.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class porousHeatTransferModels Declaration
\*---------------------------------------------------------------------------*/

class porousHeatTransferModels
:
    public PtrList<porousHeatTransferModel>
{
private:

    // Private Member Functions

        //- No copy construct
        porousHeatTransferModels(const porousHeatTransferModels&) = delete;

        //- No copy assignment
        void operator=(const porousHeatTransferModels&) = delete;


protected:

    // Protected data

        //- Reference to the mesh database
        const fvMesh& mesh_;

        //- Reference to the porosity
        const volScalarField& porosity_;

        //- Specific area [m^-1]
        volScalarField Asf_;

        //- Heat transfer coefficient [W/m^2/K]
        volScalarField hsf_;

public:

    //- Constructor
    porousHeatTransferModels
    (
        const fvMesh& mesh, 
        const dictionary& dict,
        const bool DarcyVelcoty
    );

    //- Destructor
    ~porousHeatTransferModels() = default;


    // Member Functions

        //- Return active status
        bool active(const bool warn = false) const;

        //- Reset the source list
        void reset(const dictionary& dict);

        //- Update heat transfer coefficient
        void update();

        //- Return const access to the specific area
        const volScalarField& Asf() const;
        
        //- Return const access to the heat transfer coefficient
        const volScalarField& hsf() const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
