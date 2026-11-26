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
    heat transfer coefficient for porous foam (Voronoi structure)
    
    Nu = (8.35-7.4*\phi)*(1 - 0.11 Re^{0.2}*Pr^{1/3})
        + (3.92 - 7.67*\phi + 3.96*(\phi)^2)*Re^{0.7}*Pr^{1/3}

    Re = \frac{rho*u*d_{eqv}}{mu}

    h_{sf} = \frac{Nu*kappa}{d_{eqv}}

    d_{eqv} = \frac{\phi*6.0}{A_{sf}}

    d_{eqv}             | equivalent spherical diameter
    A_{sf}              | specific area
    \phi                | porosity

    valid for \phi between (0.877, 0.948), Re between (10, 500)

    Das Surish, Senijders S., Deen N. G., et al., Drag and heat transfer closures for realistic 
    numerically generated random open-cell solid foams using an immersed boundary method. 
    Chem. Eng. Sci., 2018, 183, 260-274

SourceFiles
    DasSurish.C
\*---------------------------------------------------------------------------*/


#ifndef Foam_heatTransferModel_DasSaurishHeatTransfer_H
#define Foam_heatTransferModel_DasSaurishHeatTransfer_H

#include "porousHeatTransferModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace heatTransferModels
{

/*---------------------------------------------------------------------------*\
                         Class CodedHeatTransferModel Declaration
\*---------------------------------------------------------------------------*/
class DasSaurishHeatTransferModel
:
    public porousHeatTransferModel
{

public:

    //- Runtime type information
    TypeName("DasSaurish");

    //- Constructor
    DasSaurishHeatTransferModel
    (
        const fvMesh& mesh,
        const dictionary& dict,
        const wordRe& cellZoneName = wordRe::null
    );

    //- Destructor
    virtual ~DasSaurishHeatTransferModel() = default;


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