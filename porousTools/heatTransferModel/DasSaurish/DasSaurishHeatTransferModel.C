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

#include "addToRunTimeSelectionTable.H"
#include "DasSaurishHeatTransferModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace heatTransferModels
    {
        defineTypeNameAndDebug(DasSaurishHeatTransferModel, 0);
        addToRunTimeSelectionTable(porousHeatTransferModel, DasSaurishHeatTransferModel, mesh);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::heatTransferModels::
DasSaurishHeatTransferModel::DasSaurishHeatTransferModel
(
    const fvMesh& mesh,
    const dictionary& dict,
    const wordRe& cellZoneName
)
:
    porousHeatTransferModel(mesh, dict, cellZoneName)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
Foam::tmp<Foam::scalarField> 
Foam::heatTransferModels::DasSaurishHeatTransferModel::value
(
    const scalarField& porosity,
    const scalarField& Asf
) const
{
    tmp<scalarField> thsf = tmp<scalarField>::New(cellZoneSize_, Zero);
    tmp<volScalarField> tkappa = thermo_.kappa();
    tmp<volScalarField> tmu = thermo_.mu();
    tmp<volScalarField> tRho = thermo_.rho();

    scalarField& hsf = thsf.ref();

    const volScalarField& alpha = thermo_.alpha();
    const volScalarField& kappa = tkappa();
    const volScalarField& mu = tmu();
    const volScalarField& rho = tRho();
    
    for(const label& id:cellZoneIDs_)
    {
        const labelList& cells = mesh_.cellZones()[id];
        forAll(cells, i)
        {
            const label celli = cells[i];
            const scalar phi = porosity[celli];
            const scalar dEqv = phi*6.0/Asf[celli];
            scalar Re = 0.0;
            if(DarcyVelocity_)
            {
                Re = rho[celli]*mag(U_[celli])*dEqv/mu[celli];
            }
            else            
            {
                Re = rho[celli]*mag(porosity[celli]*U_[celli])*dEqv/mu[celli];
            }
            const scalar Pr13 = pow(mu[celli]/alpha[celli], 1.0/3.0);
            
            const scalar Nu = (8.35-7.4*phi)*(1 - 0.11*pow(Re, 0.2)*Pr13)
                + (3.92 - 7.67*phi + 3.96*phi*phi)*pow(Re, 0.7)*Pr13;
            
            hsf[i] = Nu*kappa[celli]/dEqv;
        }
    }

    return thsf;
}

// ************************************************************************* //
