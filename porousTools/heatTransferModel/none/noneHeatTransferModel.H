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
    Foam::noneHeatTransferModel

Description

SourceFiles
    noneHeatTansfer.C
\*---------------------------------------------------------------------------*/


#ifndef Foam_heatTransferModel_noneHeatTransfer_H
#define Foam_heatTransferModel_noneHeatTransfer_H

#include "porousHeatTransferModel.H"

namespace Foam
{
namespace heatTransferModels
{

/*---------------------------------------------------------------------------*\
                         Class CodedHeatTransferModel Declaration
\*---------------------------------------------------------------------------*/
class noneHeatTransferModel
:
    public porousHeatTransferModel
{
    
    //- particle  diameter [m]
    // scalar dp_;

public:

    //- Runtime type information
    TypeName("none");

    //- Constructor
    noneHeatTransferModel
    (
        const fvMesh& mesh,
        const dictionary& dict,
        const wordRe& cellZoneName = wordRe::null
    );

    virtual ~noneHeatTransferModel() = default;
    
    virtual tmp<porousHeatTransferModel> clone() const
    {
        return porousHeatTransferModel::Clone(*this);
    }

    virtual tmp<scalarField> value
    (
        const scalarField& porosity,
        const scalarField& Asf
    ) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace heatTransferModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //