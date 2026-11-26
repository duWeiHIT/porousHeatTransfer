/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2021-2024 OpenCFD Ltd.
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
    Foam::Function1Types::CodedHeatTransferModel

Description
    heat transfer model with the code supplied by an on-the-fly compiled C++
    expression.

    The code entries:
    \plaintable
       codeInclude | include files
       codeOptions | compiler line: added to EXE_INC (Make/options)
       codeLibs    | linker line: added to LIB_LIBS (Make/options)
       localCode   | c++; local static functions
       code        | c++; return the patch values at (scalar x)
    \endplaintable

Usage
    Example:
    \verbatim
    heatTransfer
    {
        type            coded;
        
        name  myExpression;  // Name of generated heat transfer

        code
        #{
            const fvMesh& mesh = this->mesh();
            const labelList& cellZoneID = this->cellZoneIDs();
        #};

        codeInclude
        #{
            #include "volFields.H"
        #};

        codeOptions
        #{
            -I$(LIB_SRC)/finiteVolume/lnInclude
        #};
    }
    \endverbatim

Note
    The code context dictionary is simply the dictionary used to specify
    the heat transfer coefficients.

See also
    Foam::dynamicCode
    Foam::codedFixedValue
    Foam::functionEntries::codeStream

SourceFiles
    CodedHeatTransferModel.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_HeatTransfer_CodedHeatTransfer_H
#define Foam_HeatTransfer_CodedHeatTransfer_H

#include "porousHeatTransferModel.H"
#include "codedBase.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace heatTransferModels
{

/*---------------------------------------------------------------------------*\
                         Class CodedHeatTransferModel Declaration
\*---------------------------------------------------------------------------*/

class CodedHeatTransferModel
:
    public porousHeatTransferModel,
    protected codedBase
{
    // Private Data

        //- Dictionary used for model construction
        const dictionary dict_;

        const word redirectName_;

        mutable autoPtr<porousHeatTransferModel> redirectModelPtr_;


    // Private Member Functions

        //- Get reference to the underlying porousHeatTransferModel
        const porousHeatTransferModel& redirectFunction() const;


protected:

    // Protected Member Functions

        //- Mutable access to the loaded dynamic libraries
        virtual dlLibraryTable& libs() const;

        //- Description (type + name) for the output
        virtual string description() const;

        //- Clear redirected object(s)
        virtual void clearRedirect() const;

        //- Additional 'codeContext' dictionary to pass through
        virtual const dictionary& codeContext() const;

        // Get the code (sub)dictionary
        virtual const dictionary& codeDict(const dictionary& dict) const;

        // Get the code dictionary
        virtual const dictionary& codeDict() const;

        //- Adapt the context for the current object
        virtual void prepare(dynamicCode&, const dynamicCodeContext&) const;


    // Generated Methods

        //- No copy assignment
        void operator=(const CodedHeatTransferModel&) = delete;

public:

    // Static Data Members

        //- Name of the C code template to be used
        static constexpr const char* const codeTemplateC
            = "codedHeatTransferModelTemplate.C";

        //- Name of the H code template to be used
        static constexpr const char* const codeTemplateH
            = "codedHeatTransferModelTemplate.H";


    //- Runtime type information
        TypeName("coded");


    // Constructors

        //- Construct from entry name, dictionary and optional registry
        CodedHeatTransferModel
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const wordRe& cellZoneName = wordRe::null
        );

        //- Copy construct
        explicit CodedHeatTransferModel(const CodedHeatTransferModel& rhs);

        //- Return a clone
        virtual tmp<porousHeatTransferModel> clone() const
        {
            return porousHeatTransferModel::Clone(*this);
        }


    //- Destructor
    virtual ~CodedHeatTransferModel() = default;


    // Member Functions

        //- Return heat transfer value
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
