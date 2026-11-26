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
    Foam::Wakao

Description
    heat transfer coefficient for porous bed
    
    Nu = (0.255/\phi)*Pr^{1/3}*Re^{2/3}

    Re = \frac{rho*u*d_{p}}{mu}

    h_{sf} = \frac{Nu*kappa}{d_{p}}

    d_{p}  | paricle diameter

    \phi   | porosity

    Handley, D. and Heggs, P. J., Momentum and heat transfer mechanisms in regular shaped
    packings. Trans. Inst. Chem. Engrs. 1968, 46, 251-264.

SourceFiles
    WaKao.C
\*---------------------------------------------------------------------------*/



#ifndef Foam_heatTransferModel_HandleyHeatTransfer_H
#define Foam_heatTransferModel_HandleyHeatTransfer_H

#include "porousHeatTransferModel.H"

namespace Foam
{
namespace heatTransferModels
{

/*---------------------------------------------------------------------------*\
                         Class CodedHeatTransferModel Declaration
\*---------------------------------------------------------------------------*/
class HandleyHeatTransferModel
:
    public porousHeatTransferModel
{
private:
    
    //- particle  diameter [m]
    scalar dp_;

public:

    //- Runtime type information
    TypeName("Handley");

    //- Constructor
    HandleyHeatTransferModel
    (
        const fvMesh& mesh,
        const dictionary& dict,
        const wordRe& cellZoneName = wordRe::null
    );

    virtual ~HandleyHeatTransferModel() = default;
    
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