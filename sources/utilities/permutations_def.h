/*
  This is permutations_def.h. This file contains the definitions of the
  template functions declared in permutations.h

  Copyright (C) 2004,2005 Fokko du Cloux
  part of the Atlas of Lie Groups and Representations

  For license information see the LICENSE file
*/

/*
  This file contains the definitions of the template functions declared in
  permutations.h
*/

#include <cassert>
#include "bitmap.h"

namespace atlas {

namespace permutations {

/* we leave |pull_back| with implicit instantiation, as the types to
   substitute for |T| (|DescentStatus|, |KGB_base::KGBfields|) are complicated
   and hard/impossible to specify in the file permutations.cpp, while the
   contents of that file is not visible when those types \emph{are} available.
*/

/* Permute the entries of |v| by "pulling back" through our permutation |pi|,
   so that |result[i]==v[pi[i]]| for all |i| afterwards.
*/
template<typename T,typename A>
std::vector<T,A> Permutation::pull_back(const std::vector<T,A>& v) const
{
  assert(v.size()==size());

  std::vector<T,A> result; result.reserve(size());

  for (auto x : *this)
    result.push_back(v[x]);

  return result;
}

/* The method |permute| also could apply to all kinds of (local) types,
   so it is reasonable (and necessary) to instantiate it implicitly
*/

/*
  Applies our permutation |pi| to the vector |v|. In other words, we send each
  entry v[i] to the new position v[pi[i]]; this means that afterwards for all
  |i|: |new_v[pi[i]]==old_v[i]|, or equivalently $new_v[i]=old_v[pi^{-1}[i]]$.
  This notion of permuting an arbitrary sequence is a left action of $S_n$.

  This is pulling back (right multiplication) through the inverse permutation.

  We are able to perform this permutation essentially in-place, using an
  auxiliary bitmap. Pushing forwards through a cycle does however require 3
  assignments (a swap) per step, while backwards a single assignment would do
*/
template<typename T,typename A>
  void Permutation::permute(std::vector<T,A>& v) const
{
  assert(v.size()>=size());
  const Base& pi=*this;
  bitmap::BitMap seen(size()); // initialized empty

  for (size_t i = 0; i < size(); ++i)
    if (not seen.isMember(i))
    {
      seen.insert(i);
      if (pi[i]!=i)
      {
	T tmp=v[i]; // avoid accessing |v[i]| all the time
	for (size_t j=pi[i]; j!=i; j=pi[j]) // cycle from |pi[i]| to |i|
	{
	  std::swap(tmp,v[j]); // transpose |tmp] with other members in order
	  seen.insert(j);
	}
	v[i]=tmp;
      }
    }
}

/*
  Ranking determines for each rank |i| the position of element ranked |i| among
  elements of the range. Thus |ranking(a.begin(),a.end(),less).pull_back(a)| is
  a stable-sorted reordering of a vector |a|. In fact we find the ranking by
  stable-sorting the elements onto which their original position is tacked, and
  then retaining only the |Permutation| whose entries are those positions.
*/
template<typename InputIt, typename Compare, typename>
  Permutation ranking(InputIt first, InputIt last, Compare less)
{
  using T = typename std::iterator_traits<InputIt>::value_type;
  using val_pos = std::pair<T,unsigned long>;
  std::vector<val_pos> aux;
  aux.reserve(std::distance(first,last));
  unsigned long i=0;
  for (auto it=first; it!=last; ++it)
    aux.emplace_back(*it,i++);

  std::stable_sort(aux.begin(),aux.end(),
		   [&less](const val_pos x,const val_pos& y)
		   { return less(x.first,y.first); });

  Permutation result(aux.size());
  for (unsigned long k=0; k<aux.size(); ++k)
    result[k]=aux[k].second;
  return result;
}

/*
  Standardization is a method of associating to a sequence of numbers |a| a
  permutation |pi|, such that |a[i]<a[j]| implies |pi[i]<pi[j], and
  |a[i]==a[j]| implies that |pi[i]<pi[j] is equivalent to |i<j|. Equivalently,
  setting |a=standardization(a).permute(a)| amounts to stable sorting of |a|.
*/
template<typename InputIt, typename Compare, typename>
  Permutation standardization(InputIt first, InputIt last, Compare less)
{ return Permutation(ranking(first,last,less),-1); }

} // |namespace permutations|

} // |namespace atlas|
