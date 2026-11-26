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

    Nu = 2.0 + 1.1*Pr^{1/3}*Re^{0.6}

    Re = \frac{rho*u*d_{p}}{mu}

    h_{sf} = \frac{Nu*kappa}{d_{p}}

    d_{p}   | paricle diameter

    \phi    | porosity

    Wakao N., Kaguei S., and Funazkri T., Effect of fluid dispersion coefficients 
    on particle-to-fluid heat transfer coefficients in packed beds, Chem. Eng. Sci,
    1979, 34(3), 325-336.

SourceFiles
    WaKao.C
\*---------------------------------------------------------------------------*/


#ifndef Foam_heatTransferModel_WakaoHeatTransfer_H
#define Foam_heatTransferModel_WakaoHeatTransfer_H

#include "porousHeatTransferModel.H"

namespace Foam
{
namespace heatTransferModels
{

/*---------------------------------------------------------------------------*\
                         Class CodedHeatTransferModel Declaration
\*---------------------------------------------------------------------------*/
class WakaoHeatTransferModel
:
    public porousHeatTransferModel
{
private:
    
    //- particle  diameter [m]
    scalar dp_;

public:

    //- Runtime type information
    TypeName("Wakao");

    //- Constructor
    WakaoHeatTransferModel
    (
        const fvMesh& mesh,
        const dictionary& dict,
        const wordRe& cellZoneName = wordRe::null
    );

    virtual ~WakaoHeatTransferModel() = default;
    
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
