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
    heat transfer coefficient for porous foam (topo-based structure).
    Experiment data for Al2O3, Mullite(3Al2O3 2SiO2) and  
    Oxidic-BondedSiliconCarbide (OBSiC)
    
    Nu = 0.45*C_{Re}*C_{geo}*Hg^{1/3}*Pr^{1/3}

    C_{Re} = (\frac{Re+1}{Re+1000})^0.25

    C_{geo} = 1.0

    Hg = 110*Re + 1.45*Re^{2}

    Re = \frac{rho*u*d_{h}}{mu}

    d_{h} = \frac{\phi*4.0}{A_{sf}}

    l = d_{s} + d_{p}

    h_{sf} = \frac{Nu*kappa}{d_{h}}

    d_{h}               | equivalent hydraulic diameter
    d_{s}               | diameter of strut
    d_{c}               | diameter of pore
    A_{sf}              | specific area
    \phi                | porosity

    valid for \phi between (0.75, 0.85), PPI between (10, 45), Re between (40, 2000)

    Dietrich B., Heat transfer coefficients for solid ceramic sponges – Experimental 
    results and correlation, Int J. Heat Mass Transf, 2013, 61, 627-637

SourceFiles
    Dietrich.C
\*---------------------------------------------------------------------------*/



#ifndef Foam_heatTransferModel_DietrichHeatTransfer_H
#define Foam_heatTransferModel_DietrichHeatTransfer_H

#include "porousHeatTransferModel.H"

namespace Foam
{
namespace heatTransferModels
{

/*---------------------------------------------------------------------------*\
                         Class CodedHeatTransferModel Declaration
\*---------------------------------------------------------------------------*/
class DietrichHeatTransferModel
:
    public porousHeatTransferModel
{

public:
    
    //- Runtime type information
    TypeName("Dietrich");

    //- Constructor
    DietrichHeatTransferModel
    (
        const fvMesh& mesh,
        const dictionary& dict,
        const wordRe& cellZoneName = wordRe::null
    );

    virtual ~DietrichHeatTransferModel() = default;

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