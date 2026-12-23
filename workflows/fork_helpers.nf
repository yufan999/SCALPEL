/* fork: helper functions shared by the process files */

/* "<script>=<md5>" of the src/ scripts a process runs. Nextflow hashes the source text of the script block and the values
of the global variables it names, not the content of the scripts it calls, so -resume reused results of an older script.
Assign the token to a script-level variable (no `def`) and name that variable in the script block. A direct call
to src_version() or a local `def` in the block does NOT enter the hash (tested, see APA_AGENT_CHANGES.md). */
def src_version(List names) {
    return names.collect { name -> "${name}=${file("${moduleDir}/../src/${name}", checkIfExists: true).text.md5()}" }.join(' ')
}

/* true when `chr` is listed in the comma-separated parameter value `allowed`. Pass params.<name> from the script block, so
that its value enters the task hash; a parameter read inside a function does not */
def chr_listed(allowed, chr) {
    return (allowed instanceof String ? allowed : '').split(',').collect { it.trim() }.contains(chr.toString())
}
