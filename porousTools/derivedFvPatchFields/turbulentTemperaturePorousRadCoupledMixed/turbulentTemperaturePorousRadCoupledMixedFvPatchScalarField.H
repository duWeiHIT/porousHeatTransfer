/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2018 OpenCFD Ltd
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
    Foam::compressible::
        turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField

Description
    Mixed boundary condition for temperature and radiation heat transfer
    to be used for in multiregion cases with local thermal non-equilibrium
    in porous

Usage
    \table
        Property     | Description                                   | Required    | Default value
        Tnbr         | name of the nbr region field                  | no          | T
        qrNbr        | name of the radiative flux in the nbr region  | no          | none
        qr           | name of the radiative flux in this region     | no          | none
        region       | region name to which this BC belongs          | yes
        kappaMethod  | Thermal conductivity method                   | yes
        kappa        | Name of thermal conductivity field            | no          | none
        phi          | Name of mass flux                             | no          | phi
    \endtable

    Example of the boundary condition specification on the porous region,
    which is implemented in porous fluid phase
    (However, implemented in both solid and fliud phase of porous is OK)
    \verbatim
    <patchName>
    {
        type            compressible::turbulentTemperaturePorouseRadCoupledMixed;
        Tnbr            T;
        qrNbr           none;
        qr              none;
        kappaMethod     porousFluidThermo;
        region          porousFluid;
        samplePorousRegion  porous;
        value           uniform 300;
    }
    \endverbatim

    Needs to be on underlying mapped(Wall)FvPatch.


SourceFiles
    turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef TurbulentTemperaturePorousRadCoupledMixedFvPatchScalarField_H
#define TurbulentTemperaturePorousRadCoupledMixedFvPatchScalarField_H

#include "mixedFvPatchFields.H"
#include "temperatureCoupledBase.H"
#include "scalarList.H"
#include "mappedPatchFieldBase.H"
#include "writeFile.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace compressible
{

/*---------------------------------------------------------------------------*\
    Class turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField
:
    public mixedFvPatchScalarField,
    public temperatureCoupledBase,
    public mappedPatchFieldBase<scalar>,
    public functionObjects::writeFile
{
public:

     // Data types

        //- Enumeration listing the region
        enum regionType
        {
            mtPorousFluid,
            mtPorousSolid,
            mtSolid,
        };

    //- region type names
    static const Enum<regionType> regionTypeNames_;

protected:

    // Private data

        //- region type
        regionType region_;

        //- Name of the porous solid region
        word samplePorousRegion_;
        
        //- Name of field on the neighbour region
        const word TnbrName_;

        //- Name of the radiative heat flux in the neighbour region
        const word qrNbrName_;

        //- Name of the radiative heat flux in local region
        const word qrName_;

        //- Log-file output frequency
        scalar logInterval_;

        //- Index of previous execution
        label executionIndex_;

        //- Flag to enable verbose output with extra fields
        const bool verbose_;

        //- Name of output-field prefix (in verbose mode)
        const word prefix_;

        //- Calculate coefficients for assembly matrix
        // tmp<Field<scalar>> coeffs
        // (
        //     fvMatrix<scalar>& matrix,
        //     const Field<scalar>&,
        //     const label
        // ) const;

        //- Return local alphaSfDelta
        tmp<scalarField> alphaSfDelta() const;
        
        //- Return requested field from the object registry
        //- or create+register the field to the object registry
        volScalarField& getOrCreateField(const word& fieldName) const;

        //- Store heat-transfer coeff fields to facilitate postprocessing
        void storeHTCFields
        (
            const word& prefix,
            const scalarField& q,
            const scalarField& htc
        ) const;
        
        //- Flag to allow writing to file
        bool writeFile();


        // functionObjects::writeFile

        //- Write file header information
        void writeFileHeader(Ostream& os);

public:

    //- Runtime type information
    TypeName("compressible::turbulentTemperaturePorousRadCoupledMixed");


    // Constructors

        //- Construct from patch and internal field
        turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct by mapping given
        //  turbulentTemperatureCoupledBaffleMixedFvPatchScalarField onto a
        //  new patch
        turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField
        (
            const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct from patch, internal field and dictionary
        turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );
        
        //- Construct as copy setting internal field reference
        turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField
        (
            const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct as copy
        turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField
        (
            const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField
                (
                    *this
                )
            );
        }

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchScalarField>
            (
                new turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField
                (
                    *this,
                    iF
                )
            );
        }

    // Member functions
    
        //- Map (and resize as needed) from self given a mapping object
        virtual void autoMap
        (
            const fvPatchFieldMapper&
        );

        //- Reverse map the given fvPatchField onto this fvPatchField
        virtual void rmap
        (
            const fvPatchField<scalar>&,
            const labelList&
        );
        
        //- which region of this BC belongs
        const regionType&  region() const;

        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Manipulate matrix
        virtual void manipulateMatrix
        (
            fvMatrix<scalar>& matrix,
            const label iMatrix,
            const direction cmpt
        );

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace compressible
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
