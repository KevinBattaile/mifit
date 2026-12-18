#ifndef mifit_jobs_OpenJobResults_h
#define mifit_jobs_OpenJobResults_h

#include <string>
#include <QStringList>

class OpenJobResults
{
public:
    /**
     * Lets the user pick result files from the job directory plus any
     * extra files (absolute or workdir-relative) reported by the job itself.
     */
    static void prompt(const std::string &workdir, const std::string &jobName = "",
                       const QStringList &extraFiles = QStringList());

    /**
     * Opens the newest session (or newest PDB/MTZ) without prompting.
     * @return false if no result files were found
     */
    static bool autoLoad(const std::string &workdir, const QStringList &extraFiles = QStringList());
};

#endif
