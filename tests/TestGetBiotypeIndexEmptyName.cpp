/* -------------------------------------------------------------------------- *
 *                    Regression test for biotype lookup                      *
 * -------------------------------------------------------------------------- *
 * The set overload of getBiotypeIndex strips leading digits from atom names. *
 * Before the fix, an empty atom name gave substr(npos), which threw.         *
 * This test checks that the lookup skips empty names and does not throw.     *
 * -------------------------------------------------------------------------- */

#include "SimTKmolmodel.h"
#include <exception>
#include <iostream>
#include <set>
#include <string>

using namespace SimTK;

// The set overload of getBiotypeIndex is declared in the internal header
// CompoundRep.h. Declare it here so the test uses only public headers.
namespace SimTK {
BiotypeIndex getBiotypeIndex(const std::set<Compound::Name>& resNames,
                             const std::set<Compound::AtomName>& atomNames,
                             Ordinality::Residue ordinality);
} // namespace SimTK

// Run one lookup. Return 0 on success. Print a message and return 1 on failure.
static int runLookup(const std::set<Compound::AtomName>& atomNames,
                     const std::string& description,
                     bool requireInvalid)
{
    try {
        std::set<Compound::Name> resNames;
        resNames.insert("MET");
        BiotypeIndex index = getBiotypeIndex(resNames, atomNames, Ordinality::Any);
        if (requireInvalid && index.isValid()) {
            std::cerr << "FAIL: " << description
                      << " returned a valid BiotypeIndex" << std::endl;
            return 1;
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "EXCEPTION THROWN for " << description
                  << ": " << e.what() << std::endl;
        return 1;
    } catch (...) {
        std::cerr << "UNKNOWN EXCEPTION THROWN for " << description << std::endl;
        return 1;
    }
}

int main() {
    // An empty atom name alone must not throw. The result must be invalid.
    std::set<Compound::AtomName> emptyName;
    emptyName.insert("");
    if (runLookup(emptyName, "empty atom name", true) != 0) return 1;

    // A mixed set with an empty name and a real name must not throw.
    std::set<Compound::AtomName> mixedNames;
    mixedNames.insert("");
    mixedNames.insert("N");
    if (runLookup(mixedNames, "mixed empty and real atom names", false) != 0) return 1;

    // A real atom name must not throw. The result may be valid or invalid.
    std::set<Compound::AtomName> realName;
    realName.insert("N");
    if (runLookup(realName, "real atom name", false) != 0) return 1;

    return 0;
}
