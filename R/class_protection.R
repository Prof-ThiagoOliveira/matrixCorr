# Objects returned by ccc(), ccc_rm_ustat() and pbcor() carry a first class
# "mc_ccc" or "mc_pbcor" ahead of the historical classes "ccc" and "pbcor".
# cccrm registers print() and summary() methods for "ccc", and WRS2 a print()
# method for "pbcor". matrixCorr therefore registers its print() and summary()
# methods for the prefixed classes only, so that neither package can replace
# the other's methods whichever is loaded last. Methods that no other package
# defines (plot(), ci(), confint() and summary() for "pbcor") stay registered
# for the historical classes and are reached by inheritance.
NULL
