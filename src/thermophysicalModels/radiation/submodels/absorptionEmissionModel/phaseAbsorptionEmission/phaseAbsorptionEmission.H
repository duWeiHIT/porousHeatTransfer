/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2019 OpenCFD Ltd.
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
    Foam::radiation::phaseAbsorptionEmission

Group
    grpRadiationAbsorptionEmissionSubModels

Description

    phaseAbsorptionEmission radiation absorption/emission for multiphase.

    phaseAbsorptionEmissionCoeffs
    {
        emissivity 0.0; make nosense
        absorptivity
        {
            water  822930.6;
            vapour  0.0;
        }
        n
        {
            water  1.160;
            vapour uniform 1.0;
        }
    }

SourceFiles
    phaseAbsorptionEmission.C

\*---------------------------------------------------------------------------*/

#ifndef phaseAbsorptionEmission_H
#define phaseAbsorptionEmission_H

#include "absorptionEmissionModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace radiation
{

/*---------------------------------------------------------------------------*\
                  Class phaseAbsorptionEmission Declaration
\*---------------------------------------------------------------------------*/

class phaseAbsorptionEmission
:
    public absorptionEmissionModel
{

private:

    // Private data

        //- Absorption model dictionary
        dictionary coeffsDict_;

        //- Emission coefficient / [1/m]
        dimensionedScalar e_;
        
        //- Absorption coefficient for each phase / [1/m]
        HashTable<scalar> phasesAbsorptivity_;
        
        //- Refractive index for each phase / [-]
        HashTable<scalar> phasesRefractiveIndex_;


        void setAbsorptionEmission(const fvMesh& mesh);


public:

    //- Runtime type information
    TypeName("phaseAbsorptionEmission");


    // Constructors

        //- Construct from components
        phaseAbsorptionEmission
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~phaseAbsorptionEmission();


    // Member Functions

        // Access

            // Absorption coefficient

                //- Absorption coefficient
                tmp<volScalarField> aCont(const label bandI = 0) const;


            // Emission coefficient

                //- Emission coefficient
                tmp<volScalarField> eCont(const label bandI = 0) const;


            // Emission contribution

                //- Emission contribution
                tmp<volScalarField> ECont(const label bandI = 0) const;

            //dw::Add
                //- Refractive index
                tmp<volScalarField> n(const label bandI = 0) const;
            //dw::End  
                //- Flag for whether the absorption/emission is for a grey gas
                virtual bool isGrey() const
                {
                    return true;
                }

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace radiation
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
