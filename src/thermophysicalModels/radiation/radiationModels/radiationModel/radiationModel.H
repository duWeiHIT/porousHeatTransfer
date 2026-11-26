/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2017 OpenCFD Ltd.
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

Namespace
    Foam::radiation

Description
    Namespace for radiation modelling

Class
    Foam::radiation::radiationModel

Description
    Top level model for radiation modelling

SourceFiles
    radiationModel.C
    radiationModelNew.C

\*---------------------------------------------------------------------------*/

#ifndef radiationModel_H
#define radiationModel_H

#include "IOdictionary.H"                           /*IO字典类头文件*/
#include "autoPtr.H"                                /*智能指针类头文件*/
#include "runTimeSelectionTables.H"                 /*运行时选择表头文件*/      
#include "volFields.H"                              /*体积场类头文件*/
#include "fvMatricesFwd.H"                          /*有限体积矩阵类前向声明头文件*/
#include "Switch.H"                                 /*开关类头文件*/
#include "absorptionEmissionModel.H"                /*吸收发射模型类头文件*/

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class basicThermo;
class fvMesh;

namespace radiation
{

// Forward declaration of classes
//class absorptionEmissionModel;
class scatterModel;
class sootModel;

/*---------------------------------------------------------------------------*\
                       Class radiationModel Declaration
\*---------------------------------------------------------------------------*/

class radiationModel
:
    public IOdictionary
{
public:

    // Static data

        //- Static name external radiative fluxes
        static const word externalRadHeatFieldName_;

        //- Static name for primary solar fluxes
        static const word primaryFluxName_;

        //- Static name for reflected solar fluxes
        static const word relfectedFluxName_;
    //dw::Add
        //- Static name for radiationProperties dictionary name
        static const word radiationDict_;
    //dw::End
protected:

    // Protected data

        //- Reference to the mesh database
        const fvMesh& mesh_;

        //- Reference to the time database
        const Time& time_;

        //- Reference to the temperature field
        const volScalarField& T_;

        //- Radiation model on/off flag
        Switch radiation_;

        //- Radiation model dictionary
        dictionary coeffs_;

        //- Radiation solver frequency - number flow solver iterations per
        //  radiation solver iteration
        label solverFreq_;

        //- Flag to enable radiation model to be evaluated on first iteration
        bool firstIter_;
    //dw::Add
        //- Number of wavelength bands
        label nBands_;
    //dw::End
        // References to the radiation sub-models

            //- Absorption/emission model
            autoPtr<absorptionEmissionModel> absorptionEmission_;

            //- Scatter model
            autoPtr<scatterModel> scatter_;

            //- Soot model
            autoPtr<sootModel> soot_;
            
        //dw::Add
            //- List of wavelength bands for multi-band radiation model
            List<vector2D> bands_;

            //- Total wavelength for multi-band radiation model
            scalar totalWaveLength_;

            //- Name of the solid temperature field for multi-phase radiation model
            word TSolidName_;

            //- Flag to enable multi-phase radiation model with absorption/emission
            bool absorpPhaseLTNE_;
        //dw::End
private:

    // Private Member Functions
        //dw::modified
        //- Create IO object if dictionary is present
        IOobject createIOobject(const fvMesh& mesh) const;
        //dw::end
        //- Initialise
        void initialise();

        //- No copy construct
        radiationModel(const radiationModel&) = delete;

        //- No copy assignment
        void operator=(const radiationModel&) = delete;


public:

    //- Runtime type information
    TypeName("radiationModel");


    // Declare runtime constructor selection table
        declareRunTimeSelectionTable
        (
            autoPtr,
            radiationModel,
            T,
            (
                const volScalarField& T
            ),
            (T)
        );

        declareRunTimeSelectionTable
        (
            autoPtr,
            radiationModel,
            dictionary,
            (
                const dictionary& dict,
                const volScalarField& T
            ),
            (dict, T)
        );


    // Constructors

        //- Null constructor
        radiationModel(const volScalarField& T);

        //- Construct from components
        radiationModel
        (
            const word& type, 
            const volScalarField& T
        );

        //- Construct from components
        radiationModel
        (
            const word& type,
            const dictionary& dict,
            const volScalarField& T
        );


    // Selectors

        //- Return a reference to the selected radiation model
        static autoPtr<radiationModel> New(const volScalarField& T);

        //- Return a reference to the selected radiation model
        static autoPtr<radiationModel> New
        (
            const dictionary& dict,
            const volScalarField& T
        );

    //- Destructor
    virtual ~radiationModel();


    // Member Functions

        // Edit

            //- Main update/correction routine
            virtual void correct();

            //- Solve radiation equation(s)
            virtual void calculate() = 0;

            //- Read radiationProperties dictionary
        //dw::Modify
            virtual bool read();
        //dw::End

        // Access

            //- Radiation model on/off flag
            const Switch radiation() const
            {
                return radiation_;
            }

            //- Return access to the temperature field
            const volScalarField& T() const noexcept { return T_; }

            //- Source term component (for power of T^4)
            virtual tmp<volScalarField> Rp() const = 0;

            //- Source term component (constant)
            virtual tmp<volScalarField::Internal> Ru() const = 0;

            //- Energy source term
            virtual tmp<fvScalarMatrix> Sh
            (
                const basicThermo& thermo,
                const volScalarField& he
            ) const;

            //- Temperature source term
            virtual tmp<fvScalarMatrix> ST
            (
                const dimensionedScalar& rhoCp,
                volScalarField& T
            ) const;

            //- Temperature source term
            virtual tmp<fvScalarMatrix> ST
            (
                const volScalarField& rhoCp,
                volScalarField& T
            ) const;

            virtual tmp<fvScalarMatrix> ST
            (
                tmp<volScalarField> trhoCp,
                volScalarField& T
            ) const;

            //- Temperature source term
            virtual tmp<fvScalarMatrix> ST
            (
                volScalarField& T
            ) const;
        //dw::Add
            //- Temperature source term for phase i
            virtual tmp<fvScalarMatrix> phaseST
            (
                volScalarField& T,
                const label phaseI
            ) const;

            //- Energy source term for phase i
            virtual tmp<fvScalarMatrix> phaseSh
            (
                const basicThermo& thermo,
                volScalarField& he,
                const label phaseI
            ) const;
        //dw::End

            //- Access to absorptionEmission model
            const absorptionEmissionModel& absorptionEmission() const;

            //- Access to scatter model
            const scatterModel& scatter() const;

            //- Access to soot Model
            const sootModel& soot() const;
        //dw::Add

            //- Return the flag to enable multi-phase radiation model with absorption/emission
            bool absorpPhaseLTNE() const
            {
                return absorpPhaseLTNE_;
            }

            //- Return the name of the solid temperature field for multi-phase radiation model
            word TSolidName() const
            {
                return TSolidName_;
            }

            //- Ruturn the number of wavelength bands for multi-band radiation model
            label nBands() const;

            //- Return the flag to enable multi-band radiation model
            bool Gray() const;

            //- Const access to the band i - defaults to Vector2D::one for grey
            //  absorption/emission
            const vector2D& bands(const label i) const;

            //- access to the total waveLength - defaults to one for grey
            //  absorption/emission
            scalar totalWaveLength();
        //dw::End
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#define addToRadiationRunTimeSelectionTables(model)                            \
                                                                               \
    addToRunTimeSelectionTable                                                 \
    (                                                                          \
        radiationModel,                                                        \
        model,                                                                 \
        dictionary                                                             \
    );                                                                         \
                                                                               \
    addToRunTimeSelectionTable                                                 \
    (                                                                          \
        radiationModel,                                                        \
        model,                                                                 \
        T                                                                      \
    );

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace radiation
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
