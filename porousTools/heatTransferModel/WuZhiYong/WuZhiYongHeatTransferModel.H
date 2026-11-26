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
    heat transfer coefficient for porous foam (Kelvin structure)
    
    Nu = (
            32.504*\phi^{0.38} - 109.94*\phi^{1.38} 
            + 166.65*\phi^{2.38} + 86.98*\phi^{3.38}
        )*Re^{0.438}

    h_{sf} = \frac{Nu*kappa}{d_{c}^{2}*A_{sf}}

    Re = \frac{rho*u*d_{c}}{mu}

    d_{c}                   | cell  diameter
    A_{sf}                  | specific area
    \phi                    | porosity

    valid for \phi between (0.66, 0.93), Re between (70, 800)

    Wu Zhiyong, Caliot Cyril, Flamant Gilles, et al., Numerical simulation of convective 
    heat transfer between air flow and ceramic foams to optimise volumetric solar air 
    receiver performances. Int. J. Heat Mass Transf., 2011, 54(7-8), 1527-1537

SourceFiles
    WuZhiYong.C
\*---------------------------------------------------------------------------*/


#ifndef Foam_heatTransferModel_WuZhiYongHeatTransfer_H
#define Foam_heatTransferModel_WuZhiYongHeatTransfer_H

#include "porousHeatTransferModel.H"

namespace Foam
{
namespace heatTransferModels
{

/*---------------------------------------------------------------------------*\
                         Class CodedHeatTransferModel Declaration
\*---------------------------------------------------------------------------*/
class WuZhiYongHeatTransferModel
:
    public porousHeatTransferModel
{
private:
    
    //- cell  diameter [m]
    scalar dc_;

public:

    //- Runtime type information
    TypeName("WuZhiYong");
    
    //- Constructor
    WuZhiYongHeatTransferModel
    (
        const fvMesh& mesh,
        const dictionary& dict,
        const wordRe& cellZoneName = wordRe::null
    );

    virtual ~WuZhiYongHeatTransferModel() = default;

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