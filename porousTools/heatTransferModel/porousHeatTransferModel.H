/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2012-2018 OpenFOAM Foundation
    Copyright (C) 2021-2023 OpenCFD Ltd.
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
    Foam::porousHeatTransferModel

Description
    Top level model for heat transfer models

SourceFiles
    porousHeatTransferModel.C
    heatTransferModelNew.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_porousHeatTransferModel_H
#define Foam_porousHeatTransferModel_H

#include "fvMesh.H"                     /*有限体积法网格头文件*/
#include "dictionary.H"                 /*字典类头文件*/
#include "Function1.H"                  /*函数头文件*/
#include "runTimeSelectionTables.H"     /*运行时选择机制（RTS)头文件*/
#include "fluidThermo.H"                /*流体热物性头文件*/

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class porousHeatTransferModel Declaration
\*---------------------------------------------------------------------------*/

class porousHeatTransferModel
:
    public refCount
{
protected:

    // Protected Data

        //- Reference to the mesh database
        const fvMesh& mesh_;

        //- Model coefficient dictionary
        const dictionary modelDict_;

        //- thermophysical model of fluid
        const fluidThermo& thermo_;

        //- Name of velocity field
        word UName_;

        //- Velocity field
        const volVectorField& U_;

        //- heat transfer active flag
        bool active_;

        //- Darcy velocity flag
        bool DarcyVelocity_;

        //- Name(s) of cell-zone
        wordRe zoneName_;

        //- Cell zone IDs
        labelList cellZoneIDs_;

        //- Grid number of all cell zones 
        label cellZoneSize_;

        //- Local specific area
        autoPtr<Function1<scalar>> ASfCoeffPtr_;

        //- No copy assignment
        void operator=(const porousHeatTransferModel&) = delete;

public:

    //- Runtime type information
    TypeName("porousHeatTransferModel");

    //- Selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        porousHeatTransferModel,
        mesh,
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const wordRe& cellZoneName
        ),
        (mesh, dict, cellZoneName)
    );

    //- Constructor
    porousHeatTransferModel
    (
        const fvMesh& mesh,
        const dictionary& dict,
        const wordRe& cellZoneName = wordRe::null
    );

    //- Selector
    static autoPtr<porousHeatTransferModel> New
    (
        const fvMesh& mesh,
        const dictionary& dict,
        const wordRe& cellZoneName = wordRe::null,
        const word& redirectType = word::null
    );


    //- Destructor
    virtual ~porousHeatTransferModel() = default;


    // Member Functions
        //- Return a clone
        virtual tmp<porousHeatTransferModel> clone() const = 0;

         //- Clone a porousHeatTransferModel
        template<class Derived>
        static tmp<porousHeatTransferModel> Clone(const Derived& model)
        {
            return tmp<porousHeatTransferModel>(new Derived(model));
        }

        //- Return heat transfer value
        virtual tmp<scalarField> value
        (
            const scalarField& porosity,
            const scalarField& Asf
        ) const = 0;

        //- update the heat transfer coefficient of the cell zone(s)
        virtual void update
        (
            scalarField& hsf,
            const scalarField& porosity,
            const scalarField& Asf 
        ) const;

        // Calculate the specific area of the cell zone(s)
        void calcAsf(scalarField& psi) const;

        //- Return const access to mesh
        inline const fvMesh& mesh() const;

        //- Return const access to the heat tranfer active flag
        inline bool active() const;

        //- Return const access to the Darcy velocity flag
        inline bool DarcyVelocity() const;

        //- Return access to the Darcy velocity flag
        inline bool DarcyVelocity(bool value);

        //- Return const access to the cell zone IDs
        inline const labelList& cellZoneIDs() const;

        //- Return dictionary for model coeffcient
        inline const dictionary& modelDict() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "porousHeatTransferModelI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
