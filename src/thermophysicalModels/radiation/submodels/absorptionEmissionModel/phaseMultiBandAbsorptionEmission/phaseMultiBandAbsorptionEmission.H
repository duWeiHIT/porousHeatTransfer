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
    Foam::radiation::phaseMultiBandAbsorptionEmission

Group
    grpRadiationAbsorptionEmissionSubModels

Description

    phaseMultiBandAbsorptionEmission radiation absorption/emission for multiphase.

    phaseMultiBandZoneAbsorptionEmissionCoeffs
    {
        emissivity uniform 0.0;
        absorptivity
        {
            water 
            5
            (
                18.9
                2298.1
                9941.8
                159297.7
                822930.6
            );
            vapour uniform 0.0;
        }
        n
        {
            water 
            5
            (
                1.330
                1.311
                1.261
                1.189
                1.160
            );
            vapour uniform 1.0;
        }
    }

SourceFiles
    phaseMultiBandAbsorptionEmission.C

\*---------------------------------------------------------------------------*/

#ifndef phaseMultiBandZoneAbsorptionEmission_H
#define phaseMultiBandZoneAbsorptionEmission_H

#include "absorptionEmissionModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace radiation
{

/*---------------------------------------------------------------------------*\
                  Class phaseMultiBandAbsorptionEmission Declaration
\*---------------------------------------------------------------------------*/

class phaseMultiBandAbsorptionEmission
:
    public absorptionEmissionModel
{

private:

    // Private data

        //- Absorption model dictionary
        dictionary coeffsDict_;

        //-  Emissivity coefficients outside cellSets
        scalarList emissivity_;

        //- Absorption coefficient for each phase / [1/m]
        HashTable<scalarList> phasesAbsorptivities_;

        //- Refractive index for each phase / [-]
        HashTable<scalarList> phasesRefractiveIndices_;

        //- Set absorption and emission coefficients for each phase
        void setAbsorptionEmission
        (
            const dictionary& dict,
            const fvMesh& mesh
        );

        //- Read scalarList from entry
        void read
        (
            const word& name,
            const entry& e,
            scalarList& list
        ) const;

public:

    //- Runtime type information
    TypeName("phaseMultiBandAbsorptionEmission");


    // Constructors

        //- Construct from components
        phaseMultiBandAbsorptionEmission
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~phaseMultiBandAbsorptionEmission();


    // Member Functions

        // Access
                // virtual const vector2D& bands(const label n) const;
            // Absorption coefficient

                //- Absorption coefficient
                tmp<volScalarField> aCont(const label bandI) const;


            // Emission coefficient

                //- Emission coefficient
                tmp<volScalarField> eCont(const label bandI) const;


            // Emission contribution

                //- Emission contribution
                tmp<volScalarField> ECont(const label bandI) const;

            //dw::Add
                // refractive index
                tmp<volScalarField> n(const label bandI = 0) const;
            //dw::End
                virtual bool isGrey() const
                {
                    return false;
                }

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace radiation
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
