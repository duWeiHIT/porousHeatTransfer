/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2012-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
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

#include "porousHeatTransferModel.H"
#include "volFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(porousHeatTransferModel, 0);
    defineRunTimeSelectionTable(porousHeatTransferModel, mesh);
}


// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::porousHeatTransferModel::porousHeatTransferModel
(
    const fvMesh& mesh,
    const dictionary& dict,
    const wordRe& cellZoneName
)
:
    mesh_(mesh),
    modelDict_(dict.subOrEmptyDict("heatTransfer")),
    thermo_(mesh.lookupObject<fluidThermo>(basicThermo::dictName)),
    UName_(modelDict_.getOrDefault<word>("UName", "U")),
    U_(mesh.lookupObject<volVectorField>(UName_)),
    active_(true),
    DarcyVelocity_(false),
    zoneName_(cellZoneName),
    cellZoneIDs_(),
    cellZoneSize_(0),
    ASfCoeffPtr_(Function1<scalar>::New("ASf", modelDict_, &mesh))
{
    if (zoneName_.empty())
    {
        modelDict_.readIfPresent("active", active_);
        dict.readEntry("cellZone", zoneName_);
    }

    cellZoneIDs_ = mesh_.cellZones().indices(zoneName_);

    for(const label& id:cellZoneIDs_)
    {
        const labelList& cells = mesh_.cellZones()[id];

        cellZoneSize_ += cells.size();
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::porousHeatTransferModel::update
(
    scalarField& hsf,
    const scalarField& porosity,
    const scalarField& Asf
) const
{
   
    tmp<scalarField> thsfZone = this->value(porosity,Asf);
    const scalarField& hsfZone = thsfZone();
    for(const label& id:cellZoneIDs_)
    {
        const labelList& cells = mesh_.cellZones()[id];
        forAll(cells, i)
        {
            const label celli = cells[i];
            hsf[celli] = hsfZone[i];
        }
    }
}

void Foam::porousHeatTransferModel::calcAsf(scalarField& psi) const
{
    for(const label& id:cellZoneIDs_)
    {
        const labelList& cells = mesh_.cellZones()[id];
        for(const label& celli:cells)
        {
            scalar x0 = mesh_.cellCentres()[celli][0];
            psi[celli] = ASfCoeffPtr_->value(x0);
        }
    }
}



// ************************************************************************* //
