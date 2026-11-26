/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2021 OpenCFD Ltd.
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

\*---------------------------------------------------------------------------*/

#include "addToRunTimeSelectionTable.H"
#include "dynamicCode.H"
#include "dynamicCodeContext.H"
#include "dictionaryContent.H"
#include "CodedHeatTransferModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace heatTransferModels
    {
        defineTypeNameAndDebug(CodedHeatTransferModel, 0);
        addToRunTimeSelectionTable(porousHeatTransferModel, CodedHeatTransferModel, mesh);
    }
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

Foam::dlLibraryTable&
Foam::heatTransferModels::CodedHeatTransferModel::libs() const
{
    return mesh().time().libs();
}


Foam::string
Foam::heatTransferModels::CodedHeatTransferModel::description() const
{
    return "CodedHeatTransferModel " + redirectName_;
}


void Foam::heatTransferModels::CodedHeatTransferModel::clearRedirect() const
{
    redirectModelPtr_.reset(nullptr);
}


const Foam::dictionary&
Foam::heatTransferModels::CodedHeatTransferModel::codeContext() const
{
    // What else would make sense?
    return modelDict_;
}


const Foam::dictionary&
Foam::heatTransferModels::CodedHeatTransferModel::codeDict
(
    const dictionary& dict
) const
{
    // Use named subdictionary if present to provide the code.
    // This allows running with multiple Function1s

    return
    (
        dict.found("code")
      ? dict
      : dict.subDict(redirectName_)
    );
}


const Foam::dictionary&
Foam::heatTransferModels::CodedHeatTransferModel::codeDict() const
{
    return codeDict(modelDict_);
}


void Foam::heatTransferModels::CodedHeatTransferModel::prepare
(
    dynamicCode& dynCode,
    const dynamicCodeContext& context
) const
{
    if (context.code().empty())
    {
        FatalIOErrorInFunction(dict_)
            << "No code section in input dictionary for Function1 "
            << " name " << redirectName_
            << exit(FatalIOError);
    }

    // Take no chances - typeName must be identical to redirectName_
    dynCode.setFilterVariable("typeName", redirectName_);

    // Compile filtered C template
    dynCode.addCompileFile(codeTemplateC);

    // Copy filtered H template
    dynCode.addCopyFile(codeTemplateH);

    #ifdef FULLDEBUG
    dynCode.setFilterVariable("verbose", "true");
    DetailInfo
        <<"compile " << redirectName_ << " sha1: " << context.sha1() << endl;
    #endif

    // Define Make/options
    dynCode.setMakeOptions
    (
        "EXE_INC = -g \\\n"
        "-I$(LIB_SRC)/meshTools/lnInclude \\\n"
      + context.options()
      + "\n\nLIB_LIBS = \\\n"
        "    -lOpenFOAM \\\n"
        "    -lmeshTools \\\n"
      + context.libs()
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::heatTransferModels::CodedHeatTransferModel::CodedHeatTransferModel
(
    const fvMesh& mesh,
    const dictionary& dict,
    const wordRe& cellZoneName
)
:
    porousHeatTransferModel(mesh, dict, cellZoneName),
    codedBase(),
    dict_(dict),
    redirectName_(modelDict_.get<word>("name"))
{
    this->codedBase::setCodeContext(modelDict_);

    // No additional code chunks...

    updateLibrary(redirectName_);
}


Foam::heatTransferModels::CodedHeatTransferModel::CodedHeatTransferModel
(
    const CodedHeatTransferModel& rhs
)
:
    porousHeatTransferModel(rhs),
    codedBase(),
    dict_(rhs.dict_),
    redirectName_(rhs.redirectName_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

const Foam::porousHeatTransferModel&
Foam::heatTransferModels::CodedHeatTransferModel::redirectFunction() const
{
    if (!redirectModelPtr_)
    {
        redirectModelPtr_.reset
        (
            porousHeatTransferModel::New
            (
                mesh_,
                dict_,
                zoneName_,
                redirectName_
            )
        );

        // Forward copy of codeContext to the code template
        auto* contentPtr =
            dynamic_cast<dictionaryContent*>(redirectModelPtr_.get());

        if (contentPtr)
        {
            contentPtr->dict(this->codeContext());
        }
        else
        {
            WarningInFunction
                << redirectName_ << " Did not derive from dictionaryContent"
                << nl << nl;
        }
    }
    return *redirectModelPtr_;
}


Foam::tmp<Foam::scalarField> 
Foam::heatTransferModels::CodedHeatTransferModel::value
(
    const scalarField& porosity,
    const scalarField& Asf
) const
{
    // Ensure library containing user-defined code is up-to-date
    updateLibrary(redirectName_);

    return redirectFunction().value(porosity, Asf);
}

// ************************************************************************* //
