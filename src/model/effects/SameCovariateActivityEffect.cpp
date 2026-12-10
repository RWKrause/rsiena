/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: SameCovariateActivityEffect.cpp
 *
 * Description: This file contains the implementation of the
 * SameCovariateActivityEffect class.
 *****************************************************************************/

#include <cmath>
#include "SameCovariateActivityEffect.h"
#include "utils/SqrtTable.h"
#include "utils/Utils.h"
#include "network/Network.h"
#include "model/variables/NetworkVariable.h"
#include "network/IncidentTieIterator.h"
#include "model/EffectInfo.h"


namespace siena
{

/**
 * Constructor.
 * @param[in] pEffectInfo the effect descriptor
 * @param[in] squared indicates if the covariate values must be squared
 */
SameCovariateActivityEffect::SameCovariateActivityEffect(
		const EffectInfo * pEffectInfo, bool same, bool recip) :
	CovariateDependentNetworkEffect(pEffectInfo)
{
	this->lsame = same;
	this->lrecip = recip;
	this->lsqrt = (pEffectInfo->internalEffectParameter() == 2);
	this->lsqrtTable = SqrtTable::instance();
}


/**
 * Determines the condition combining everything
 */

bool SameCovariateActivityEffect::lcondition1(int theAlter, double theOwnValue) const
{
	return ((fabs(this->value(theAlter) - theOwnValue) < EPSILON) &&
			(!lrecip | (this->inTieExists(theAlter))));
}


bool SameCovariateActivityEffect::lcondition2(int theAlter, double theOwnValue) const
{
	return ((fabs(this->value(theAlter) - theOwnValue) >= EPSILON) &&
			(!lrecip | (this->inTieExists(theAlter))));
}

double SameCovariateActivityEffect::changeStat(double d) const
{
	if (this->lsqrt)
	{
		return(((d+1)*this->lsqrtTable->sqrt(d+1)) - (d * this->lsqrtTable->sqrt(d)));
	}
	else
	{
		return((2*d) + 1);
	}	
}

/**
 * Calculates the contribution of a tie flip to the given actor.
 */
// For recip this is not very efficient, because each alter has the same contribution;
// could be made more efficient by preprocessEgo?
double SameCovariateActivityEffect::calculateContribution(int alter) const
{
	double myvalue = this->value(this->ego());
	double egoCount = 0;
	const Network * pNetwork = this->pNetwork();
	for (IncidentTieIterator iter = pNetwork->outTies(this->ego());
		iter.valid();
		iter.next())
	{
		int h = iter.actor();
		if (lsame ? lcondition1(h, myvalue) : lcondition2(h, myvalue))
		{
			egoCount++;
		}
	}
	return this->contributionFromCount(alter, myvalue, egoCount);
}

/**
 * The change statistic of the tie to alter, given egoCount, the number of
 * ego's current out-ties that count (same or different value; for the
 * ReciAct effects also reciprocated).
 * OutAct: s_i = S f(S), the change f-increment of S without the tie, and 0
 * for a tie that does not count (since 1.3.23 such ties got changeStat(0)).
 * ReciAct: s_i = x_i+ f(R) (manual); with d0 and R0 the out-degree and the
 * count without the tie and delta = 1 if the tie counts, the change is
 * (d0 + 1) f(R0 + delta) - d0 f(R0) (it was the change of R f(R)).
 */
double SameCovariateActivityEffect::contributionFromCount(int alter,
	double myvalue, double egoCount) const
{
	bool counts = lsame ? lcondition1(alter, myvalue) :
		lcondition2(alter, myvalue);
	bool exists = this->outTieExists(alter);
	if (!lrecip)
	{
		if (!counts)
		{
			return 0;
		}
		return changeStat(exists ? egoCount - 1 : egoCount);
	}
	int delta = counts ? 1 : 0;
	int d0 = this->pNetwork()->outDegree(this->ego()) - (exists ? 1 : 0);
	int r0 = int(egoCount) - ((exists && counts) ? 1 : 0);
	if (this->lsqrt)
	{
		return (d0 + 1) * this->lsqrtTable->sqrt(r0 + delta) -
			d0 * this->lsqrtTable->sqrt(r0);
	}
	return r0 + delta * (d0 + 1);
}


/**
 * The contribution of the tie from the implicit ego to the given alter
 * to the statistic. It is assumed that preprocessEgo(ego) has been
 * called before.
 */
double SameCovariateActivityEffect::tieStatistic(int alter)
{
	double contribution = 0;
	const Network * pNetwork = this->pNetwork();

	if (!((this->missing(alter)) || (this->missing(this->ego()))))
	{
		double myvalue = this->value(this->ego());

		if (lsame)
		{
			if (lrecip | (fabs(this->value(alter) - myvalue) < EPSILON))
			{
				for (IncidentTieIterator iter = pNetwork->outTies(this->ego());
					iter.valid();
					iter.next())
				{
					// Get the receiver of the outgoing tie.
					int h = iter.actor();
					if ((!this->missing(h)) &&
							(lcondition1(h, myvalue))) // (fabs(this->value(h) - myvalue) < EPSILON))
					{
						contribution++;
					}
				}
			}
		}
		else
		{
			if (lrecip | (fabs(this->value(alter) - myvalue) >= EPSILON))
			{
				for (IncidentTieIterator iter = pNetwork->outTies(this->ego());
					iter.valid();
					iter.next())
				{
					// Get the receiver of the outgoing tie.
					int h = iter.actor();
					if ((!this->missing(h)) &&
							(lcondition2(h, myvalue)))
							//(fabs(this->value(h) - myvalue) >= EPSILON))
					{
						contribution++;
					}
				}
			}
		}
	}
	if (this->lsqrt)
	{
		return this->lsqrtTable->sqrt(contribution);
	}
	else
	{
		return contribution;
	}
}

/**
 * Batched contributions: the count over the ego's out-ties does not depend
 * on the alter and is computed once (same values as calculateContribution).
 */
void SameCovariateActivityEffect::calculateContributions(const int * alters,
	int count, double * out) const
{
	if (count <= 0)
	{
		return;
	}
	double myvalue = this->value(this->ego());
	const Network * pNetwork = this->pNetwork();
	double egoCount = 0;
	for (IncidentTieIterator iter = pNetwork->outTies(this->ego());
		iter.valid();
		iter.next())
	{
		int h = iter.actor();
		if (lsame ? lcondition1(h, myvalue) : lcondition2(h, myvalue))
		{
			egoCount++;
		}
	}
	for (int k = 0; k < count; k++)
	{
		out[k] = this->contributionFromCount(alters[k], myvalue, egoCount);
	}
}

}
