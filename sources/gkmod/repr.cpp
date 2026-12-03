/*
  This is repr.cpp

  Copyright (C) 2009-2022 Marc van Leeuwen
  part of the Atlas of Lie Groups and Representations

  For license information see the LICENSE file
*/

#include "repr.h"

#include <memory> // for |std::unique_ptr|
#include <cstdlib> // for |std::abs|
#include <algorithm> // for |std::fill|
#include <cassert>
#include <map> // used in computing |reducibility_points|
#include <iostream> // for progress reports and easier debugging
#include "error.h"

#include "arithmetic.h"
#include "matreduc.h"

#include "tits.h"
#include "kgb.h"	// various methods
#include "blocks.h"	// the |blocks::common_block| class, |dual_involution|
#include "subsystem.h" // |SubSystem| methods
#include "alcoves.h"
#include "K_repr.h"

#include "kl.h"

#include "ext_block.h"
#include "ext_kl.h"

#include "basic_io.h"   // lookup of |operator<<| instances

#define block_at_FA 1 // we migrate to only generating blocks at FA integrality

namespace atlas {
  namespace repr {

bool StandardRepr::operator== (const StandardRepr& z) const
{ return x_part==z.x_part and y_bits==z.y_bits
  and infinitesimal_char==z.infinitesimal_char;
}

size_t StandardRepr::hashCode(size_t modulus) const
{ size_t hash=
    x_part + 375*y_bits.data().to_ulong()+83*infinitesimal_char.denominator();
  const Ratvec_Numer_t& num=infinitesimal_char.numerator();
  for (unsigned i=0; i<num.size(); ++i)
    hash= 11*(hash&(modulus-1))+num[i];
  return hash &(modulus-1);
}

StandardReprMod StandardReprMod::mod_reduce
  (const Rep_context& rc, const StandardRepr& sr)
{
  KGBElt x = sr.x();
  auto gam_lam = sr.gamma() - rho(rc.root_datum()) - rc.lambda_rho(sr);
  rc.involution_table().real_unique(rc.kgb().inv_nr(x),gam_lam);
  return StandardReprMod(x,std::move(gam_lam));
}

StandardReprMod StandardReprMod::build
  (const Rep_context& rc, KGBElt x, RatWeight gam_lam)
{
  rc.involution_table().real_unique(rc.kgb().inv_nr(x),gam_lam);
  return StandardReprMod(x,std::move(gam_lam)); // ctor normalizes |gam_lam|
}

size_t StandardReprMod::hashCode(size_t modulus) const
{ size_t hash = x_part + 47*gamlam.denominator();
  for (auto entry : gamlam.numerator())
    hash= 11*hash+entry;
  return hash &(modulus-1);
}

codec::codec
  (const InnerClass& ic, InvolutionNbr inv, const int_Matrix& int_simp_coroots)
    : coroots_matrix(int_simp_coroots)
    , diagonal(), in(), out()
{
  const auto image_basis = ic.involution_table().theta_1_image_basis(inv);

  // image in int-orth quotient of $-1$ eigenlattice, using coroot coordinates
  int_Matrix A = coroots_matrix * image_basis, row,col;

  diagonal=matreduc::diagonalise(A,row,col); // now |diagonal| gives |row*A*col|
  // ensure |diagonal| entries positive, since we shall be reducing modulo them
  if (diagonal.size()>0 and diagonal[0]<0) // only this entry might be negative
  {
    diagonal[0] = -diagonal[0];
    row.rowMultiply(0u,-1); // restablish relation |row*A*col==diagonal|
  }

  auto rank = diagonal.size(); // number of coordinates retained
  in  = std::move(row); // keep full coordinate transform
  out = image_basis * // usage of |col| matrix always followed by |image_basis|
      col.block(0,0,col.n_rows(),rank); // chop off part for final zero entries
}

int_Vector codec::internalise (const RatWeight& gamma_lambda) const
{
  auto eval = // vector of evaluations on the integrally simple coroots
    coroots_matrix * gamma_lambda.numerator(); // mat * vec -> vec (long)
  if (eval.is_zero())
    return int_Vector(in.n_rows(),0); // maybe save some work here
  for (auto& entry : eval) // denominator was ignored so far; divide by it now
  {
    assert(entry%gamma_lambda.denominator()==0);
    entry /= gamma_lambda.denominator();
  }
  return in * int_Vector(eval.begin(),eval.end());
}

// left-append |ww| to the (integral) subsystem transformation recorded in |loc|
void Rep_context::extend (const WeylWord& ww, locator& loc) const
{
  const auto& W = Weyl_group();
  sl_list<RootNbr>& images = loc.simp_int; // positive generators of the system
  for (unsigned int i=ww.size(); i-->0; )
  { weyl::Generator s=ww[i];
    RootNbr alpha = root_datum().simpleRootNbr(s);
    // only incorporate |s| if |alpha| is not in the subsystem:
    if (std::none_of(images.wcbegin(),images.wcend(),
		     [alpha](RootNbr im){ return im==alpha; }))
    {
      W.left_multiply(loc.w,s);
      for (auto& im : images)
	rd.simple_reflect_root(s,im);
    }
  }
  Permutation pi = permutations::standardization
    (images.wcbegin(),images.wcend(),std::less<RootNbr>{});
  loc.simple_pi.left_mult(pi);
  images.sort();
}

#if !block_at_FA
// here |gamma| determines alcove |loc|; result set from |srm| at fund. alcove
Reduced_param Reduced_param::reduce
  (const Rep_context& rc, StandardReprMod srm, const RatWeight& gamma,
   locator& loc)
{ // below |int_item| must set |loc| before argument to |transform| is evaluated
  InnerClass& ic = rc.inner_class();
  const subsystem::integral_datum_item& integral =
    ic.int_item(gamma,loc); // ensures |ic| stores result, and also sets |loc|
  rc.transform<true>(loc.w,srm); // move |srm| towards fundamental alcove
  const codec cdc = // aux object to further reduce |srm| to a |Reduced_param|
    integral.data(rc.kgb().inv_nr(srm.x()));
  int_Vector evs = cdc.internalise(srm.gamma_lambda());
  unsigned int reduction = 0; // mixed radix representation of remainders
  for (unsigned int i=0; i<cdc.diagonal.size(); ++i)
  { auto d = cdc.diagonal[i];
    reduction = d*reduction + arithmetic::remainder(evs[i],d);
  }
  return Reduced_param{ srm.x(), loc.int_syst_nr, reduction };
} // |Reduced_param::reduce|
#endif

Reduced_param Reduced_param::reduce_FA
  (const Rep_context& rc, StandardReprMod& srm, const locator& loc)
{
  rc.transform<true>(loc.w,srm); // make integrality that of our FA facet
  auto int_nr = loc.int_syst_nr;
  const codec cdc = // aux object to further reduce |srm| to a |Reduced_param|
    rc.inner_class().build_codec(int_nr,rc.kgb().inv_nr(srm.x()));
  int_Vector evs = cdc.internalise(srm.gamma_lambda());
  unsigned int reduction = 0; // mixed radix representation of remainders
  for (unsigned int i=0; i<cdc.diagonal.size(); ++i)
  { auto d = cdc.diagonal[i];
    reduction = d*reduction + arithmetic::remainder(evs[i],d);
  }
  return Reduced_param{ srm.x(), int_nr, reduction };
} // |reduce_FA|

#if !block_at_FA
// here alcove already recorded in |loc| is used; otherwise is like |reduce|
Reduced_param Reduced_param::co_reduce
  (const Rep_context& rc, StandardReprMod srm, const locator& loc)
{ rc.transform<true>(loc.w,srm);
  const auto& integral = rc.inner_class().int_item(loc.int_syst_nr);
  const auto codec = integral.data(rc.kgb().inv_nr(srm.x()));
  auto evs = codec.internalise(srm.gamma_lambda());
  unsigned int reduction = 0; // mixed radix representation of remainders
  for (unsigned int i=0; i<codec.diagonal.size(); ++i)
  { auto d = codec.diagonal[i];
    reduction = d*reduction + arithmetic::remainder(evs[i],d);
  }
  return Reduced_param{ srm.x(), loc.int_syst_nr, reduction };
}
#endif

size_t Reduced_param::hashCode(size_t modulus) const
{ size_t hash = (2049ull * x + int_sys_nr)*17 + evs_reduced;
  return hash &(modulus-1);
}


Rep_context::Rep_context(RealReductiveGroup &G_R)
  : rd(G_R.root_datum()) // cast to |const|
  , ic(G_R.innerClass()) // keep as non |const|
  , twisted_W(G_R.twistedWeylGroup()) // cast to |const|
  , i_tab(ic.involution_table()) //  cast to |const|
  , KGB_set(G_R.kgb()) // cast to |const|
  , G(G_R) // keep as non |const|
{}

const TwistedInvolution Rep_context::involution_of_Cartan(size_t cn) const
{ return inner_class().involution_of_Cartan(cn); }

// Height is $\max_{w\in W} \< \rho^v*w , (\theta+1)\gamma >$
unsigned int Rep_context::height(Weight theta_plus_1_gamma) const
{
  const auto& rd=root_datum();
  int result = rd.dual_twoRho().dot(rd.make_dominant(theta_plus_1_gamma));
  assert(result>=0); assert(result%2==0);
  return static_cast<unsigned int>(result/2);
}

RatWeight Rep_context::gamma
  (KGBElt x, const Weight& lambda_rho, const RatWeight& nu) const
{
  const InvolutionTable& i_tab = involution_table();
  const RatWeight lambda = rho(root_datum())+lambda_rho;
  const RatWeight diff = lambda - nu;
  const RatWeight theta_diff(i_tab.matrix(kgb().inv_nr(x))*diff.numerator(),
			     diff.denominator()); // theta(lambda-nu)
  return ((lambda+nu+theta_diff)/=2).normalize();
}

const WeightInvolution& Rep_context::theta (const StandardRepr& z) const
{ return involution_table().matrix(kgb().inv_nr(z.x())); }

Weight Rep_context::lambda_rho(const StandardRepr& z) const
{
  const InvolutionNbr i_x = kgb().inv_nr(z.x());
  const InvolutionTable& i_tab = involution_table();
  const WeightInvolution& theta = i_tab.matrix(i_x);


  // recover $\lambda-\rho$ from doubled projections on eigenspaces $\theta$
  const RatWeight gam_rho = z.gamma() - rho(root_datum());
  auto th1_gam_rho_num = // numerator of $(1+\theta)*(\gamma-\rho)$, 64 bits
    gam_rho.numerator() + theta*gam_rho.numerator();

  Weight th1_gam_rho(th1_gam_rho_num.size());
  for (unsigned i=0; i<th1_gam_rho_num.size(); ++i)
  {
    assert(th1_gam_rho_num[i]%gam_rho.denominator()==0);
    th1_gam_rho[i] = th1_gam_rho_num[i]/gam_rho.denominator();
  }

  // the next addition is |Weight::operator+(Weight&&) const &|:
  return ( th1_gam_rho + i_tab.y_lift(i_x,z.y()) ) / 2; // exact division
}

// compute $\gamma-\lambda$ from $(1-\theta)(\gamma-\lambda)=2(\gamma-\lambda)$
RatWeight Rep_context::gamma_lambda
  (InvolutionNbr i_x,  const TorusPart& y_bits, const RatWeight& gamma) const
{
  const InvolutionTable& i_tab = involution_table();
  const WeightInvolution& theta = i_tab.matrix(i_x);

  // |y_lift(i_x,y_bits==(1-theta)*(lambda-rho)|; get |(1-theta)(gamma-lambda)|
  const RatWeight gamma_rho = gamma - rho(root_datum());
  return (gamma_rho-theta*gamma_rho - i_tab.y_lift(i_x,y_bits))
    /static_cast<arithmetic::Numer_t>(2);
}

// compute $\gamma-\lambda-\rho$ from same information; with respect to above,
// change from subtracting |(1-theta)*rho| to adding |(1+theta)*rho|
RatWeight Rep_context::gamma_lambda_rho (const StandardRepr& sr) const
{
  const InvolutionTable& i_tab = involution_table();
  InvolutionNbr i_x = kgb().inv_nr(sr.x());
  const WeightInvolution& theta = i_tab.matrix(i_x);
  const RatWeight& gamma = sr.gamma();

  return (  gamma - theta*gamma
	 + (i_tab.theta_plus_1_rho(i_x) - i_tab.y_lift(i_x,sr.y()))
	 ) /static_cast<arithmetic::Numer_t>(2);
}

RatWeight Rep_context::gamma_0 (const StandardRepr& z) const
{
  const InvolutionTable& i_tab = involution_table();
  const auto& theta = i_tab.matrix(kgb().inv_nr(z.x()));
  return ((z.gamma()+theta*z.gamma())/=2).normalize();
}

RatWeight Rep_context::nu(const StandardRepr& z) const
{
  const InvolutionTable& i_tab = involution_table();
  const auto& theta = i_tab.matrix(kgb().inv_nr(z.x()));
  return ((z.gamma()-theta*z.gamma())/=2).normalize();
}


bool Rep_context::is_parity_at_0(RootNbr i,const StandardRepr& z) const
{
  const RootDatum& rd = root_datum();
  const InvolutionNbr i_x = kgb().inv_nr(z.x());
  const InvolutionTable& i_tab = involution_table();
  const RootNbrSet& real_roots = i_tab.real_roots(i_x);
  assert(real_roots.isMember(i));
  const RootNbrSet non_real_roots = ~real_roots; // the complement

  const Coweight& alpha_hat = rd.coroot(i);

  Weight theta_1_lamrho = i_tab.y_lift(i_x,z.y()); // |(1-theta)*lam_rho|
  int eval = // twice evaluation of |alpha_hat| on |\lambda-\rho_{rea]}|
    alpha_hat.dot(theta_1_lamrho+rd.twoRho(non_real_roots));
  assert (eval%2==0); // because |\lambda-\rho_{real}| is integral
  return eval%4!=0;
}

bool Rep_context::is_parity(RootNbr i,const StandardRepr& z) const
{
  assert(involution_table().real_roots(kgb().inv_nr(z.x())).isMember(i));
  RatNum eval = z.gamma().dot_Q(root_datum().coroot(i)).normalize();
  assert(eval.denominator()==1); // must be an integral coroot
  return is_parity_at_0(i,z) == (eval.numerator()%2==0);
}

StandardReprMod Rep_context::inner_twisted(const StandardReprMod& z) const
{
  const auto& delta = inner_class().distinguished();
  return StandardReprMod::build(*this,kgb().twisted(z.x(),delta),
				delta*z.gamma_lambda());
}

/*
   The |evs_reduced| field of a |Reduced_param| encodes the evaluations of the
   value $\gamma-\lambda$ of a parameter on (simply-) integral coroots for
   $\gamma$. However, since $\lambda$ is defined only modulo image lattice of
   $1-\theta$, the |evs_reduced| values are effectively reduced modulo the image
   of that lattice under the integral coroot evaluation map |codec.internalise|.
   It may therefore happen, for two |StandardReprMod| values with the same
   integral system attitude and producing the same |Reduced_param|, that their
   coroot evaluations at some integral roots differ; however the integral coroot
   evaluation of the difference of their $\gamma-\lambda$ must must lie in the
   latter lattice image. The function |im_theta_1_correction| makes this explicit:
   given such a difference |diff|, it produces a weight in the image of
   $1-\theta$ that has identical integral coroot evaluations as |diff|.
 */

// fixed choice in |(1-theta)X^*| of element given integral coroots evaluations
// uses idempotence for any |codec| of: (out*.) o (. / diagonal) o internalise
Weight Rep_context::im_theta_1_correction (const RatWeight& diff, const codec& cd)
  const
{
  auto eval_v = cd.internalise(diff);
  { unsigned int i;
    for (i=0; i<cd.diagonal.size(); ++i)
    {
      assert(eval_v[i]%cd.diagonal[i]==0);
      eval_v[i]/=cd.diagonal[i];
    }
    for (; i<eval_v.size(); ++i)
      assert(eval_v[i]==0); // trailing entries are zero
    eval_v.resize(cd.diagonal.size()); // truncate them
  }

  return cd.out * eval_v;
} // |im_theta_1_correction|

// difference in $\gamma-\lambda$ from |srm0| with respect to that of |srm1|,
// for representatives of |srm0| and |srm1| with identical integral evaluations
RatWeight Rep_context::make_diff_integral_orthogonal
  (const RatWeight& gamlam, const StandardReprMod& srm) const
{
  RatWeight result = gamlam - srm.gamma_lambda();
  if (not result.is_zero()) // optimize the fairly frequent zero difference case
  { // now ensure |result| is orthogonal to integral system
    InvolutionNbr inv = kgb().inv_nr(srm.x());
    const codec cdc = inner_class().integrality_codec(srm.gamma_lambda(),inv);
    result -= im_theta_1_correction(result,cdc);
    assert((cdc.coroots_matrix*result).is_zero()); // check goal was achieved
  }
  return result;
} // |make_diff_integral_orthogonal|

/*
   The purpose of |Rep_context::make_relative_to| is to adapt |loc1.w| so that
   applying that to the facet of |srm0| (which has attitude |loc0|) returns (up
   to root translation) the facet of |srm1|, and to return the necessary initial
   shift to |srm0.gamlam| so that after multiplying by |loc1.w| we end up in
   |srm1.gamlam|. This way to generate a |StandardRepr| from a stored block
   element, a block modifier and a destination infinitesimal character, can be
   seen in action in the second |Rep_context::sr| (with |block_modifier|) below.

   The permutation |loc1.simple_pi| of simply-integral roots (due to sorting
   them after applying |w|) is also made relative to |srm0|.
 */
block_modifier Rep_context::make_relative_to
  (const StandardReprMod& srm0, const locator&  loc0,
         StandardReprMod  srm1,       locator&& loc1) const
{
  const auto& W = Weyl_group();
  W.mult(loc1.w, W.inverse(loc0.w));

  compose(loc1.simple_pi,Permutation(loc0.simple_pi,-1));

  transform<true>(loc1.w,srm1); // move back to base facet (given by |loc0|)
  return block_modifier
    (make_diff_integral_orthogonal(srm1.gamma_lambda(),srm0),std::move(loc1));
} // |make_relative_to|

void Rep_context::shift (const RatWeight& amount, StandardReprMod& srm) const
{
  srm.gamlam += amount;
  involution_table().real_unique(kgb().inv_nr(srm.x()),srm.gamlam);
} // |shift|

// |z| standard means (weakly) dominant on the (simply-)imaginary roots
bool Rep_context::is_standard(const StandardRepr& z) const
{
  const RootDatum& rd = root_datum();
  const InvolutionNbr i_x = kgb().inv_nr(z.x());
  const InvolutionTable& i_tab = involution_table();
  const Ratvec_Numer_t& numer = z.gamma().numerator();

  for (unsigned i=0; i<i_tab.imaginary_rank(i_x); ++i)
  {
    const RootNbr alpha = i_tab.imaginary_basis(i_x,i);
    if (rd.coroot(alpha).dot(numer)<0)
      return false;
  }
  return true;
} // |is_standard|

// |z| zero means that no singular simple-imaginary roots are compact; this
// code assumes |is_standard(z)|, namely |gamma| is dominant on imaginary roots
bool Rep_context::is_nonzero(const StandardRepr& z) const
{
  const RootDatum& rd = root_datum();
  const InvolutionNbr i_x = kgb().inv_nr(z.x());
  const InvolutionTable& i_tab = involution_table();
  const Ratvec_Numer_t& numer = z.gamma().numerator();

  for (unsigned i=0; i<i_tab.imaginary_rank(i_x); ++i)
  {
    const RootNbr alpha = i_tab.imaginary_basis(i_x,i);
    if (rd.coroot(alpha).dot(numer)==0 and // simple-imaginary, singular
	not kgb().simple_imaginary_grading(z.x(),alpha)) // and compact
      return false;
  }
  return true;
} // |is_nonzero|

bool Rep_context::is_normal(const StandardRepr& z) const
{
  auto z_normal = z;
  normalise(z_normal);
  return z_normal==z;
} // |is_normal|

// |z| semifinal means that no singular real roots satisfy the parity condition
// no assumptions about the real subsystem, so all real roots must be tested
bool Rep_context::is_semifinal(const StandardRepr& z) const
{
  const RootDatum& rd = root_datum();
  const InvolutionNbr i_x = kgb().inv_nr(z.x());
  const InvolutionTable& i_tab = involution_table();
  const RootNbrSet pos_real = i_tab.real_roots(i_x) & rd.posroot_set();
  const Weight test_wt = i_tab.y_lift(i_x,z.y()) // $(1-\theta)(\lambda-\rho)$
	   + rd.twoRho()-rd.twoRho(pos_real); // replace $\rho$ by $\rho_R$

  for (RootNbrSet::iterator it=pos_real.begin(); it(); ++it)
  {
    const Weight& av = root_datum().coroot(*it);
    if (av.dot(z.gamma().numerator())==0 and
	av.dot(test_wt)%4 !=0) // singular yet odd on shifted lambda
      return false;
  }
  return true;
} // |is_semifinal|

bool Rep_context::is_final(const StandardRepr& z) const
{
  const RootDatum& rd = root_datum();
  const InvolutionTable& i_tab = involution_table();
  const auto& numer = z.gamma().numerator();
  KGBElt x=z.x();
  const InvolutionNbr i_x = kgb().inv_nr(x);

  for (weyl::Generator s=0; s<rd.semisimple_rank(); ++s)
  {
    auto v = rd.simpleCoroot(s).dot(numer);
    if (v<0)
      return false; // unless |gamma| is dominant, we just say "no"
    else if (v==0)
      switch (kgb().status(s,x))
      {
      case gradings::Status::Complex:
	if (kgb().isDescent(s,x))
	  return false;
	break;
      case gradings::Status::ImaginaryCompact:
	return false; // certainly fails |is_nonzero|
      case gradings::Status::Real:
	if (rd.simpleCoroot(s).dot(i_tab.y_lift(i_x,z.y()))%4!=0)
	  return false;
      default: {} // ImaginaryNoncompact is fine
      } // tests on |v|
  } // |for(s)|
  return is_nonzero(z); // check \emph{all} simply-imaginary coroots
} // |is_final|


#if 0
unsigned int Rep_context::orientation_number(StandardRepr z) const
{
  const RootDatum& rd = root_datum();
  const InvolutionTable& i_tab = involution_table();
  const InvolutionNbr i_x = kgb().inv_nr(z.x());
  const RootNbrSet real = i_tab.real_roots(i_x);
  const Permutation& root_inv = i_tab.root_involution(i_x);
  const Ratvec_Numer_t& numer = z.gamma().numerator();
  const arithmetic::Numer_t denom = z.gamma().denominator();
  const Weight test_wt = // representative of a class modulo $2(1-\theta)(X^*)$
    i_tab.y_lift(i_x,z.y()) +rd.twoRho() -rd.twoRho(real);

  unsigned count = 0;

  for (unsigned i=0; i<rd.numPosRoots(); ++i)
  {
    const RootNbr alpha = rd.posRootNbr(i);
    const Coweight& av = root_datum().coroot(alpha);
    const arithmetic::Numer_t num = av.dot(numer);
    if (num%denom!=0) // skip integral roots
    { if (real.isMember(alpha))
      {
	auto eps = av.dot(test_wt)%4==0 ? 0 : denom;
	if ((num>0) == // either positive for gamma and oriented, or neither
	    (arithmetic::remainder(num+eps,2*denom) < denom))
	  ++count;
      }
      else // complex root
      {
	assert(i_tab.complex_roots(i_x).isMember(alpha));
	const RootNbr beta = root_inv[alpha];
	if (i<rd.rt_abs(beta) // consider only first of 2 conjugate coroot pairs
	    and (num>0)!=(root_datum().coroot(beta).dot(numer)>0))
	  ++count;
      }
    }
  }
  return count;
} // |orientation_number|
#else
unsigned int Rep_context::orientation_number(StandardRepr z) const
{
  make_dominant(z);

  const RootDatum& rd = root_datum();
  KGBElt x = z.x();
  const InvolutionTable& i_tab = involution_table();
  const InvolutionNbr i_x = kgb().inv_nr(x);
  RootNbrSet non_int_pos = rd.posroot_set();
  for (RootNbr alpha : integrality_poscoroots(rd,z.gamma()))
    non_int_pos.remove(rd.posRootNbr(alpha));
  const RootNbrSet& real = i_tab.real_roots(i_x);

  unsigned count = 0;

  for (RootNbr alpha : i_tab.complex_roots(i_x) & non_int_pos)
    count += static_cast<unsigned int>(i_tab.complex_is_descent(i_x,alpha));

  assert(count%2==0); // each complex quadruple contibutes either 0 or 2
  count/=2; // we just want to count the contrinuting quadruples

  auto gam_lam_rhoR = // $\gamma-\lambda+\rho_\R$
    z.gamma()-rho(rd)+RatWeight(rd.twoRho(real),2)-lambda_rho(z);
  for (RootNbr alpha : real & non_int_pos)
    if (gam_lam_rhoR.dot_Q(root_datum().coroot(alpha)).floor()%2==0)
      ++count;

  return count;
} // |orientation_number|
#endif

RankFlags Rep_context::singular_simples (const StandardRepr& z) const
{
  const auto& rd=root_datum();
  assert(is_dominant_ratweight(rd,z.infinitesimal_char));
  const auto& numer = z.infinitesimal_char.numerator();
  RankFlags result;
  for (weyl::Generator s=0; s<rd.semisimple_rank(); ++s)
    result.set(s,rd.simpleCoroot(s).dot(numer)==0);
  return result;
}

WeylElt Rep_context::complex_descent_w (KGBElt x, RankFlags singulars) const
{
  const auto& W = Weyl_group();
  WeylElt w;
  { RankFlags::iterator it; // need this explicitly for final |do|-|while| test
    do
      for (it=singulars.begin(); it(); ++it)
	if (kgb().isComplexDescent(*it,x))
	{
	  auto s=*it;
	  x = kgb().cross(s,x);
	  W.mult(w,s); // right multiply
	  break; // out of the loop |for(it)|
	} // |if(isComplexDescent)|
    while (it()); // wait until inner loop runs to completion
  }
  return w;
}

void Rep_context::make_dominant(StandardRepr& z) const
{
  const RootDatum& rd = root_datum();

  // the next 3 variables are not |const|; they're modified in the loop below
  Weight lr = lambda_rho(z);
  KGBElt& x = z.x_part; // the |z.x_part| will be modified in-place
  Ratvec_Numer_t& numer = // and |z.infinitesimal_char| as well
    z.infinitesimal_char.numerator();

  { weyl::Generator s;
    do
      for (s=0; s<rd.semisimple_rank(); ++s)
	if (rd.simpleCoroot(s).dot(numer)<0)
	{
	  int offset; // used to pivot |lr| around $\rho_r-\rho$
	  switch (kgb().status(s,x))
	  {
	  case gradings::Status::Complex: offset = 1; break;
	  case gradings::Status::Real:    offset = 0; break;
	  default: // |s| is an imaginary root; we will not cope with that here
	    throw std::runtime_error("Non standard parameter in make_dominant");
	  }
	  rd.simple_reflect(s,numer); // real or complex reflection of |gamma|
	  rd.simple_reflect(s,lr,offset);
	  x = kgb().cross(s,x);
	  break; // out of the loop |for(s)|
	} // |if(v<0)| and |for(s)|
    while (s<rd.semisimple_rank()); // wait until inner loop runs to completion
  }
  z.y_bits = involution_table().y_pack(kgb().inv_nr(x),lr);
} // |make_dominant|

// apply sequence of cross actions by singular complex simple generators
void Rep_context::complex_crosses (StandardRepr& z, const WeylElt& w) const
{
  const auto& rd = root_datum();
#ifndef NDEBUG
  const InvolutionTable& i_tab = involution_table();
#endif
  auto& x = z.x_part; // directly operate on |x| component inside |z|
  Weight lr = lambda_rho(z);
  // |z.infinitesimal_char| is unchanged by singular reflections

  for (auto s : Weyl_group().word(w))
  {
    assert(rd.simpleCoroot(s).dot(z.gamma().numerator())==0);
    assert(i_tab.is_complex_simple(kgb().inv_nr(x),s));
    x = kgb().cross(s,x);
    rd.simple_reflect(s, lr, 1);
  }

  // reinsert $y$ bits component
  z.y_bits = involution_table().y_pack(kgb().inv_nr(x),lr);
}

// auxiliary: move to canonical involution for (singular) |gens| subgroup of $W$
void Rep_context::to_singular_canonical(RankFlags gens, StandardRepr& z) const
{ // simply-singular coroots are simple, so no need to construct a subsystem
  TwistedInvolution tw = kgb().involution(z.x_part); // copy to be modified
  complex_crosses(z,Weyl_group().element(inner_class().canonicalize(tw,gens)));
  assert(tw == kgb().involution(z.x_part)); // coherent changes to |tw| and |z|
}

/*  Make dominant and descend though any singular complex descents

    This is a version of |finals_for| below, limited to complex transformations.
    It is used only in the deformation algorithm (whence the name), where from
    the context it is clear that |z.gamma()| remains dominant for non-complex
    simple roots; we can do with just modifying a single parameter |z| here.
*/
void Rep_context::deform_readjust(StandardRepr& z) const
{
  const RootDatum& rd = root_datum();

  // the following are non-|const|, and modified in the loop below
  Weight lr = lambda_rho(z);
  KGBElt& x = z.x_part; // so |z.x_part| will be modified in-place
  Ratvec_Numer_t& numer = // and |z.infinitesimal_char| as well
    z.infinitesimal_char.numerator();

  { weyl::Generator s; // this needs to survive the |for|, for |while| condition
    do
      for (s=0; s<rd.semisimple_rank(); ++s)
	if (kgb().status(s,x) == gradings::Status::Complex)
	{
	  auto eval = rd.simpleCoroot(s).dot(numer); // needed for sign only
	  if (eval<0)
	  { // we have crossed a complex simple coroot hyperplane
	    rd.simple_reflect(s,numer); // complex reflection of |gamma|
	    rd.simple_reflect(s,lr,1);
	    x = kgb().cross(s,x);
	    break; // out of the loop |for(s)|
	  }
	  else if (eval==0 and kgb().isDescent(s,x))
	  { // we are on a C- simple coroot hyperplane; |numer| will not change
	    rd.simple_reflect(s,lr,1);
	    x = kgb().cross(s,x);
	    break; // out of the loop |for(s)|: other complex descents possible
	  }
      } // |for(s)|
    while (s<rd.semisimple_rank()); // wait until inner loop runs to completion
  }
  z.y_bits = involution_table().y_pack(kgb().inv_nr(x),lr);
} // |deform_readjust|

/* Make dominant, then move to an elected minumum of its singular complex
   cross-orbit (in the absence of singular real descents, the minimum is unique).
   The latter is achieved by first moving to a special element in cross-orbit
   using |to_singular_canonical|, then to a minimum using |complex_descent_w|.

   This is the best normalisation we can do for general standard parameters
   without changing the number of parameters involved, as |finals_for| does.
*/
void Rep_context::normalise(StandardRepr& z) const
{
  make_dominant(z);

  RankFlags singulars = singular_simples(z);
  to_singular_canonical(singulars,z);

  complex_crosses(z,complex_descent_w(z.x(),singulars));
} // |normalise|

bool Rep_context::is_fixed (StandardRepr z, const WeightInvolution& delta) const
{
  make_dominant(z);
  to_singular_canonical(singular_simples(z),z);

  return z==twisted(z,delta);
} // |is_fixed|

// equivalence is equality after |make_dominant| and |to_singular_canonical|
bool Rep_context::equivalent(StandardRepr z0, StandardRepr z1) const
{
  if (kgb().Cartan_class(z0.x_part)!=kgb().Cartan_class(z1.x_part))
    return false; // this non-equivalence can be seen before |make_dominant|

  { // preempt failing of |make_dominant| on non standard parameters
    if (not (is_standard(z0) and is_standard(z1)))
      return z0==z1; // strict equality unless both are parameters standard
  }

  make_dominant(z0);
  make_dominant(z1);

  if (z0.infinitesimal_char!=z1.infinitesimal_char)
    return false;

  RankFlags singulars = singular_simples(z0);
  to_singular_canonical(singulars,z0);
  to_singular_canonical(singulars,z1);

  return z0==z1;
} // |Rep_context::equivalent|

StandardRepr Rep_context::scale(StandardRepr z, const RatNum& f) const
{ // we can just replace the |infinitesimal_char|, nothing else changes
  auto image = theta(z)*z.gamma();
  auto diff = z.gamma()-image; // this equals $2\nu(z)$
  z.infinitesimal_char += image;
  z.infinitesimal_char += diff*f; // now we have |(gamma_0(z)+nu(z)*f)*2|
  (z.infinitesimal_char/=2).normalize();
  return z;
} // |Rep_context::scale|


// transform |srm| into equivalent by |w|; act by complex and real actions only
template <bool left_to_right> void Rep_context::transform
  (const WeylElt& w, StandardReprMod& srm) const // here |w| is for |Weyl_group|
{
  const auto& rd = root_datum(); // actions below use unfolded letters
  const auto& kgb = this->kgb();
  KGBElt& x = srm.x_part;
  auto& gln = srm.gamlam.numerator();
  const auto den = srm.gamlam.denominator();
  if (left_to_right)
    for (weyl::Generator s : Weyl_group().word(w))
      switch (kgb.status(s,x))
      {
      case gradings::Status::Complex:
	x = kgb.cross(s,x);
	rd.simple_reflect(s,gln);
	break;
      case gradings::Status::Real:
	rd.simple_reflect(s,gln,den); // affine act with center in $-\rho_R$
	break;
      default: // |s| is an imaginary root; we will not cope with that here
	throw std::runtime_error("Bad Weyl group element SRM transform");
      }
  else
  { auto ww = Weyl_group().word(w);
    for (unsigned i=ww.size(); i-->0; )
    {
      weyl::Generator s = ww[i];
      switch (kgb.status(s,x))
      {
      case gradings::Status::Complex:
	x = kgb.cross(s,x);
	rd.simple_reflect(s,gln);
	break;
      case gradings::Status::Real:
	rd.simple_reflect(s,gln,den); // affine act with center in $-\rho_R$
	break;
      default: // |s| is an imaginary root; we will not cope with that here
	throw std::runtime_error("Bad Weyl group element SRM transform");
      }
    }
  }
  involution_table().real_unique(kgb.inv_nr(x),srm.gamlam);
} // |Rep_context::transform|

StandardRepr Rep_context::sr_gamma
  (KGBElt x, const Weight& lambda_rho, const RatWeight& gamma) const
{ // we use |lambda_rho| only for its real projection |(theta-1)/2*lambda_rho|
  // indeed there is no dependence within its $(1-\theta)(X^*)$-coset either

  const InvolutionTable& i_tab = involution_table();
  auto i_x = kgb().inv_nr(x);
  const auto& theta = i_tab.matrix(i_x);
  auto th1_gamma_num = // numerator of $(1+\theta)*\gamma$ as 64-bits vector
    gamma.numerator()+theta*gamma.numerator();

  // since $(1+\theta)*\gamma = (1+\theta)*\lambda$ it actually lies in $X^*$
  Weight th1_gamma(th1_gamma_num.size());
  for (unsigned i=0; i<th1_gamma_num.size(); ++i)
  {
    assert(th1_gamma_num[i]%gamma.denominator()==0);
    th1_gamma[i] = th1_gamma_num[i]/gamma.denominator();
  }
#ifndef NDEBUG // check that constructor below builds a valid |StandardRepr|
  {
    Weight image = // $(\theta+1)(\gamma-\rho)$
      th1_gamma-i_tab.theta_plus_1_rho(i_x);
    matreduc::find_solution(theta+1,image); // assert that a solution exists
  }
#endif

  return StandardRepr(x, i_tab.y_pack(i_x,lambda_rho), gamma,
		      height(th1_gamma));
} // |Rep_context::sr_gamma|

// the same, but moving from |gamma|
StandardRepr Rep_context::sr_gamma
  (KGBElt x, const Weight& lambda_rho, RatWeight&& gamma) const
{
  const InvolutionTable& i_tab = involution_table();
  auto i_x = kgb().inv_nr(x);
  const auto& theta = i_tab.matrix(i_x);
  auto th1_gamma_num = // numerator of $(1+\theta)*\gamma$ as 64-bits vector
    gamma.numerator()+theta*gamma.numerator();

  // since $(1+\theta)*\gamma = (1+\theta)*\lambda$ it actually lies in $X^*$
  Weight th1_gamma(th1_gamma_num.size());
  for (unsigned i=0; i<th1_gamma_num.size(); ++i)
  {
    assert(th1_gamma_num[i]%gamma.denominator()==0);
    th1_gamma[i] = th1_gamma_num[i]/gamma.denominator();
  }

  return StandardRepr(x, i_tab.y_pack(i_x,lambda_rho),std::move(gamma),
		      height(th1_gamma));
} // |Rep_context::sr_gamma|

StandardRepr Rep_context::sr
  (const StandardReprMod& srm, const RatWeight& gamma) const
{
  const auto lambda_rho = gamma.integer_diff<int>(gamma_lambda_rho(srm));
  return sr_gamma(srm.x(),lambda_rho,gamma);
} // |Rep_context::sr|

StandardRepr Rep_context::sr
  (StandardReprMod srm, const block_modifier& bm, const RatWeight& gamma)
  const
{
  srm.gamlam += bm.shift; // apply |bm.shift| first
  transform<false>(bm.w,srm); // then apply |bm.w|
  const auto lambda_rho = gamma.integer_diff<int>(gamma_lambda_rho(srm));
  return sr_gamma(srm.x_part,lambda_rho,gamma);
} // |Rep_context::sr|

// factors in (0,1] for which scaling $\nu$ might give reducibility, increasing
RatNumList Rep_context::reducibility_points(const StandardRepr& z) const
{
  const RootDatum& rd = root_datum();
  const InvolutionNbr i_x = kgb().inv_nr(z.x());
  const InvolutionTable& i_tab = involution_table();
  const Permutation& theta = i_tab.root_involution(i_x);

  const RatWeight& gamma = z.gamma();
  const Ratvec_Numer_t& numer = gamma.numerator();
  const arithmetic::Numer_t f = gamma.denominator();

/* Each real or complex descent coroot may give reducibility, under similar but
   slightly distinct conditions. In both cases the coroot considered can only
   cause reducibility if has integer evaluation on the $\gamma$ value of the
   deformed parameter, which may lead to an arithmetic progression of rational
   factors to be associated to the coroot; at the end we will compute the union
   of these progressions. There are however additional conditions, leading us to
   list fewer rational factors than those singled out by the previous sentence.

   In case of a real root, the scalar multiple of $\nu$ with evaluation $\pm1$
   at the coroot, if it exists, only gives a half-stride of the progression,
   because the parity condition alternates between successive points, and only
   when it holds is there potential reducibility associated to the coroot. In
   this case we shall contribute a the full intersection of (0,1] with an
   arithmetic progression, starting either at a whole stride or a half-stride.

   In the case of a complex complex root $\alpha$, with $\theta$ image $\beta$,
   the condition for reducibility is that the evaluation of the associated
   coroots at the infinitesimal character of the deformed parameter are both
   integer, non-zero, and of opposite signs. These evaluations are equal when
   $\nu=0$, and a multiple of $1/2$. Also the evaluations of both coroots at any
   multiple of $\nu$ are opposite numbers, so here the scalar multiple of $\nu$
   with evaluation $\pm1$ at the coroots, if it exists, gives a full stride of
   the progression. We must then however first advance (from $0$ upwards) to the
   factor that makes one of the evaluations zero, which happens after an integer
   number of half-strides depending on the evaluation at $\nu=0$, with the first
   point of the arithmetic progression being a full stride after that.
*/

  const RootNbrSet pos_real = i_tab.real_roots(i_x) & rd.posroot_set();
  const Weight lam_rho = lambda_rho(z); // needed to compute parity conditions
  const Weight two_rho_real = rd.twoRho(pos_real); // likewise

/* As a representation of an arithmetic progressions to be generated, we store
   for each a value |den|, which encodes the stride length (the half-stride will
   be $f/den$), and an associated lower bound |lwb|, limiting points generated
   to those whose number |k| of half-strides has |k>lwb|. Finally we record for
   each progression its "phase", namely the parity of |k| for which to generate
   reducibility points. For real roots we always have |lwb==0|, while for
   complex roots the parity of |lwb| matches the phase of the progression.

   To avoid redundant generation, we suppress storage for progressions already
   contained in another one present. These must have the same stride and the
   same phase, so for each combination we record the minimal |lwb| encountered.

   Since we see no easy to compute upper bound for the values of |den|, we store
   our representation of a collection of arithmetic progressions in two tables
   of type |std::map|, one for each phase, mapping each |den| to the associated
   minimal |lwb| value.
 */
  using progressions_list = std::map<long,long>;
  progressions_list evens,odds; // name indicates the parity that $k$ will have

  for (RootNbr alpha : pos_real)
  {
    arithmetic::Numer_t den = //value for which $f/den$ gives a half-stride
      rd.coroot(alpha).dot(numer); // now $\<\alpha^v,\nu>=den/d$ (real $\alpha$)
    if (den!=0) // coroots vanishing on |gamma| and |nu| give no reducibility
    {
      long lam_alpha = lam_rho.dot(rd.coroot(alpha))+rd.colevel(alpha);
      bool phase = (lam_alpha+two_rho_real.dot(rd.coroot(alpha))/2)%2 ==0;
      (phase ? odds : evens).insert(std::make_pair(std::abs(den),0));
      // if insertion fails, |lwb=0| is already recorded for |den|, so skip
    }
  }

  RootNbrSet pos_complex = i_tab.complex_roots(i_x) & rd.posroot_set();
  for (RootNbr alpha : pos_complex)
  {
    RootNbr beta=theta[alpha];
    arithmetic::Numer_t vala = rd.coroot(alpha).dot(numer);
    arithmetic::Numer_t valb = rd.coroot(beta).dot(numer);
    if (vala==0 or valb==0 or (vala>0)==(valb>0)) // signs are not opposite
      continue; // then there will be no reducibility for these coroots on (0,1]
    arithmetic::Numer_t den = vala - valb; // $2\<\alpha^v,\nu>=den/f$ (complex)
    assert(den!=0); // since |vala| and |valb| now have opposite signs
    assert((vala+valb)%f==0); // since $\<a+b,\gamma>=\<a+b,\lambda>\in\Z$
    // both coroots have equal evaluations at $\gamma-\nu$ (end of deformation)
    // each of those evaluations is |(vala+valb)/(2*f)|, a multiple of $1/2$
    // the |abs| of that multiple gives the number of half-strides to advance:
    long lwb =std::abs(vala+valb)/f; // one evaluation is 0 at $lwb*(f/den)$
    std::pair<progressions_list::iterator,bool> trial = // try insertion
      (lwb%2==0 ? evens : odds).insert(std::make_pair(std::abs(den),lwb));
    if (not trial.second and lwb<trial.first->second)
      trial.first->second=lwb; // if not new, maybe lower the old bound value
  }

  std::set<RatNum> fracs;

  for (const auto& pair : evens)
  { long den = pair.first; long lwb= pair.second;
    for (long k = f*(lwb+2); k<=den; k+=2*f)
      fracs.insert(RatNum(k,den));
  }

  for (const auto& pair : odds)
  { long den = pair.first; long lwb= pair.second;
    for (long k = lwb==0 ? f : f*(lwb+2); k<=den; k+=2*f)
      fracs.insert(RatNum(k,den));
  }

  return RatNumList(fracs.begin(),fracs.end());
} // |Rep_context::reducibility_points|


StandardRepr Rep_context::cross(weyl::Generator s, StandardRepr z) const
{
  make_dominant(z);
  const RootDatum& rd = root_datum();
  const auto& i_tab = involution_table();
  const KGB& kgb = this->kgb();
  const RatWeight& gamma = z.gamma(); // now get the infinitesimal character
  const SubSystem& subsys = SubSystem::integral(rd,gamma);

  const auto refl = subsys.reflection(s);
  const KGBElt new_x = kgb.cross(refl,z.x());
  RootNbrSet pos_neg = pos_to_neg(rd,refl);
  pos_neg &= i_tab.real_roots(kgb.inv_nr(z.x())); // only real roots for |z|
  RatWeight gamma_lambda = this->gamma_lambda(z);
  gamma_lambda -= root_sum(rd,pos_neg); // correction for $\rho_r$'s
  rd.reflect(subsys.parent_nr_simple(s),gamma_lambda.numerator());

  const Weight lambda_rho = gamma.integer_diff<int>(gamma_lambda+rho(rd));
  return sr_gamma(new_x,lambda_rho,gamma);
} // |Rep_context::cross|

StandardRepr Rep_context::cross(const Weight& alpha, StandardRepr z) const
{
  // this method does not apply or require any form of making |z| dominant first
  const RootDatum& rd = root_datum();
  KGBElt x= z.x_part;
  InvolutionNbr i_x = kgb().inv_nr(x);
  const InvolutionTable& i_tab = involution_table();

  const RatWeight& gamma=z.infinitesimal_char; // integrally dominant
  const RootNbr rt = rd.root_index(alpha);
  if (rt==rd.numRoots())
    throw std::runtime_error("Not a root");
  // the following test ensures that the |integer_diff| below won't fail
  if (rd.coroot(rt).dot(gamma.numerator())%gamma.denominator()!=0)
    throw std::runtime_error("Not an integral root");

  RatWeight gam_lam_shifted = gamma_lambda(z) +
    RatWeight(rd.twoRho(i_tab.real_roots(i_x)),2); // shift by $\rho_\R$
  Ratvec_Numer_t& lambda_numer = gam_lam_shifted.numerator();

  // transform |x|, |i_x|, and |gam_lam_shifted|, reflecting them by |alpha|
  i_x = kgb().inv_nr( x = kgb().cross(rd.reflection_word(rt),x) );
  rd.reflect(rt,lambda_numer);

  // shift back by $\rho_\R$ at (now) destination |i_x|
  gam_lam_shifted -= RatWeight(rd.twoRho(i_tab.real_roots(i_x)),2);

  const Weight lambda_rho = gamma.integer_diff<int>(gam_lam_shifted+rho(rd));
  return sr_gamma(x,lambda_rho,gamma);
} // |Rep_context::cross|

StandardRepr Rep_context::Cayley(weyl::Generator s, StandardRepr z) const
{
  make_dominant(z);
  const RootDatum& rd = root_datum();
  const auto& i_tab = involution_table();
  const KGB& kgb = this->kgb();
  const RatWeight& gamma = z.gamma(); // now get the infinitesimal character
  const SubSystem& subsys = SubSystem::integral(rd,gamma);
  const auto parent_s = subsys.parent_nr_simple(s);

  const auto& conj = subsys.to_simple(s); // word in full system
  const KGBElt conj_x = kgb.cross(conj,z.x());
  RootNbrSet pos_neg = pos_to_neg(rd,conj);
  RatWeight gamma_lambda = this->gamma_lambda(z);
  const Coweight& alpha_hat = rd.coroot(parent_s);
  KGBElt new_x;

  if (kgb.status(subsys.simple(s),conj_x)==
      gradings::Status::ImaginaryNoncompact)
  {
    new_x = kgb.cross(kgb.cayley(subsys.simple(s),conj_x),conj);

    const RootNbrSet& upstairs_real_roots = i_tab.real_roots(kgb.inv_nr(new_x));
    RootNbrSet real_flip = upstairs_real_roots;
    real_flip ^= i_tab.real_roots(kgb.inv_nr(z.x())); // remove downstairs reals

    pos_neg &= real_flip; // posroots that change real status and map to negative
    gamma_lambda += root_sum(rd,pos_neg); // correction of $\rho_r$'s

    // correct in case the parity condition fails for our raised |gamma_lambda|
    const int rho_r_corr = // integer since alpha is among |upstairs_real_roots|
      alpha_hat.dot(rd.twoRho(upstairs_real_roots))/2;
    const int eval = gamma_lambda.dot(alpha_hat);
    if ((eval+rho_r_corr)%2==0) // parity condition says it should be 1
      gamma_lambda += RatWeight(rd.root(parent_s),2); // add half-alpha
  }
  else
  {
    const auto& real_roots = i_tab.real_roots(kgb.inv_nr(z.x()));
    if (not real_roots.isMember(parent_s))
      throw error::Cayley_error();
    const int eval = gamma_lambda.dot(alpha_hat);
    const int rho_r_corr = alpha_hat.dot(rd.twoRho(real_roots))/2;
    if ((eval+rho_r_corr)%2==0) // then |s| is real nonparity at |z|
      throw error::Cayley_error();

    new_x = kgb.cross(kgb.inverseCayley(subsys.simple(s),conj_x).first,conj);

    const RootNbrSet real_flip = real_roots^i_tab.real_roots(kgb.inv_nr(new_x));
    pos_neg &= real_flip; // posroots that change real status and map to negative
    gamma_lambda += root_sum(rd,pos_neg); // correction of $\rho_r$'s
    // now |gamma_lambda| is still in the $X^*$-coset of $\gamma-\rho$; it might
    // not be in the $-1$ eigenspace for |new_x|, but |sr_gamma| projects to it
  }

  const Weight lambda_rho = gamma.integer_diff<int>(gamma_lambda+rho(rd));
  return sr_gamma(new_x,lambda_rho,gamma);
} // |Rep_context::Cayley|

/*
  Compute shift in |lambda| component of parameter for Cayley transform by a
  non-simple root $\alpha$, from involutions |theta_down| to |theta_up|, where
  |to_simple| left-conjugates root $\alpha$ to some simple root.

  Curiously, this appears to depend only on $\theta$ \emph{upstairs} and the
  conjugating element |to_simple|; an explanation is needed here. It seems to
  be because \emph{all} upstairs real roots becoming negative by the necessary
  conjugation will be downstairs complex roots (so contribute to the shift).

  Sum of positive real roots becoming negative at $\theta'=^{to\_simple}\theta$
*/
Weight Cayley_shift (const InnerClass& G,
		     InvolutionNbr theta_upstairs, // at the more split Cartan
		     const WeylWord& to_simple)
{ const RootDatum& rd=G.root_datum();
  const InvolutionTable& i_tab = G.involution_table();
  RootNbrSet S = pos_to_neg(rd,to_simple) & i_tab.real_roots(theta_upstairs);
  return root_sum(rd,S);
} // |Cayley_shift|

// a method used to ensure |z| is integrally dominant, used by |any_Cayley|
WeylWord // for |subsys|
Rep_context::make_dominant(StandardRepr& z,const SubSystem& subsys) const
{
  const RootDatum& rd = root_datum();
  KGBElt& x= z.x_part; // thiss component will be modified in place
  InvolutionNbr i_x = kgb().inv_nr(x);
  const InvolutionTable& i_tab = involution_table();

  // the following are non-|const|, and modified in the loop below
  Weight lambda2_shifted = (lambda_rho(z)*=2)
    + rd.twoRho() - rd.twoRho(i_tab.real_roots(i_x));
  Ratvec_Numer_t& gamma_num = z.infinitesimal_char.numerator();

  sl_list<weyl::Generator> result;
  { weyl::Generator s;
    do
    {
      for (s=0; s<subsys.rank(); ++s)
      {
	RootNbr alpha = subsys.parent_nr_simple(s);
	arithmetic::Numer_t v=rd.coroot(alpha).dot(gamma_num);
	if (v<0)
	{
	  if (i_tab.imaginary_roots(i_x).isMember(alpha))
	    throw std::runtime_error
	      ("Cannot make non-standard parameter integrally dominant");
	  result.push_back(s);

	  // reflect |gamma| by |alpha|
	  gamma_num.subtract(rd.root(alpha).begin(),v);
	  i_x = kgb().inv_nr( x = kgb().cross(rd.reflection_word(alpha),x) );
	  rd.reflect(alpha,lambda2_shifted);
	  break; // out of the loop |for(s)|
	} // |if(v<0)|
      } // |for(s)|
    }
    while (s<subsys.rank()); // wait until inner loop runs to completion
  }
  lambda2_shifted -= rd.twoRho() - rd.twoRho(i_tab.real_roots(i_x)); // unshift
  z.y_bits=i_tab.y_pack(i_x,lambda2_shifted/2); // insert modified bits into |z|
  return { result.to_vector() }; // convert to |WeylWord|
} // |Rep_context::make_dominant| (integrally)

StandardRepr Rep_context::any_Cayley(const Weight& alpha, StandardRepr z) const
{
  const RootDatum& rd = root_datum();
  const KGB& kgb = this->kgb();
  const InvolutionTable& i_tab = involution_table();
  const SubSystem& subsys = SubSystem::integral(rd,z.infinitesimal_char);

  // prepare: move to a situation with integrally dominant infinitesimal char.
  WeylWord w=make_dominant(z,subsys);
  KGBElt x= z.x_part; // take a working copy; don't disturb |z|
  Weight lr = lambda_rho(z); // use at end to build new parameter
  const RatWeight& infin_char=z.infinitesimal_char; // constant from here on

  // check the root argument, and if OK make the corresponding move to above
  RootNbr rt = subsys.from_parent(rd.root_index(alpha)); // |subsys| numbering
  if (rt == RootNbr(-1)) // either not a root at all or not in subsystem
    throw std::runtime_error("Not an integral root");
  // apply the integrally-dominant-making $W$ element |w| (in |subsys|) to |rt|:
  rt = subsys.permuted_root(rt,w); // now we've got the root to do Cayley by
  const RootNbr n_alpha = subsys.to_parent(rt); // for modified |alpha|

  rt = subsys.rt_abs(rt); // interpret as index of a positive root
  weyl::Generator s=subsys.simple(rt);
  WeylWord ww = subsys.to_simple(rt);
  // neither |alpha| nor |rt| will be used beyond thus point

  // now do the Cayley transform proper, with most work for handling |x|
  bool ascent; // whether forward Cayley, so that we can locate "upstairs"
  const InvolutionNbr inv0= kgb.inv_nr(x); // initial involution

  x = kgb.cross(ww,x);
  switch (kgb.status(s,x))
  {
  case gradings::Status::ImaginaryNoncompact:
    x = kgb.cayley(s,x); ascent=true; break;
  case gradings::Status::Real: // find out (at inv0) whether root is parity
    { Weight rho2_diff = rd.twoRho() - rd.twoRho(i_tab.real_roots(inv0));
      RatWeight parity_vector = // compute this at the \emph{original} x
	infin_char - lr - RatWeight(std::move(rho2_diff),2);
      if (parity_vector.dot(rd.coroot(n_alpha))%2!=0)
      { // then |alpha| was parity
	x = kgb.inverseCayley(s,x).first; // do inverse Cayley from |inv0|
	ascent=false;
	break;
      }
      // else FALL THROUGH
    }
  default: // |ImaginaryCompact| or |Complex|
    throw error::Cayley_error();
  }
  x = kgb.cross(x,ww); // finally cross back

  lr += // apply shift depending on distance from being simply-real upstairs
    Cayley_shift(inner_class(),ascent ? kgb.inv_nr(x) : inv0,ww);
  z = sr_gamma(x,lr,infin_char);

  return z;
} // |Rep_context::any_Cayley|

unsigned short Rep_context::length(StandardRepr sr)
{
  common_context ctxt(*this,sr.gamma());
  const auto rank = ctxt.subsys().rank();
  make_dominant(sr,ctxt.subsys()); // ensure KGB info is aligned with block
  StandardReprMod srm = StandardReprMod::mod_reduce(*this,sr);
  unsigned short result = 0;
retry:
  for (weyl::Generator s=0; s<rank; ++s)
  { auto stat = ctxt.status(s,srm.x());
    switch(stat.first)
    {
    case gradings::Status::ImaginaryCompact:
    case gradings::Status::ImaginaryNoncompact:
      break;
    case gradings::Status::Complex:
      if (stat.second) // descent
      {
	srm = ctxt.cross(s,srm);
	++result;
	goto retry;
      }
      break;
    case gradings::Status::Real:
      if (ctxt.is_parity(s,srm))
      {
	srm = ctxt.down_Cayley(s,srm);
	++result;
	goto retry;
      }
    } // |switch(stat.first)|
  } // |for(s)|

  return result;
}

StandardRepr Rep_context::inner_twisted(StandardRepr z) const
{
  make_dominant(z);
  return twisted(z,inner_class().distinguished());
}

StandardRepr Rep_context::twisted
  (StandardRepr z, const WeightInvolution& delta) const
{
  assert(is_dominant(z)); // this is necessary to interpret |z.x()| correctly
  const auto& i_tab = involution_table();
  const InvolutionNbr i_x0 = kgb().inv_nr(z.x());
  z.x_part = kgb().twisted(z.x_part,delta);
  const InvolutionNbr i_x1 =  kgb().inv_nr(z.x()); // destination involution
  z.y_bits = i_tab.y_act(i_x0,i_x1,z.y_bits,delta);
  z.infinitesimal_char = delta*z.infinitesimal_char;
  return z;
}


bool StandardRepr::operator<(const StandardRepr& s) const
{
  if (height()!=s.height()) // order by increasing height first
    return height()<s.height();
  if (x()!=s.x()) // then order by decreasing numeric value of |x|
    return x()>s.x(); // (height tends to change in opposite sense to |x|)
  if (y()!=s.y()) // then order by increasing internal value of |y|
    return y()<s.y(); // uses |SmallBitVector::operator<|, internal comparison

  // finally in rare cases individual components of |gamma| need comparison
  auto r_vec = s.gamma().numerator()*gamma().denominator(); // cross multiply
  auto s_vec = gamma().numerator()*s.gamma().denominator(); // cross multiply

  return r_vec<s_vec;
}

SR_poly Rep_context::scale(const SR_poly& P, const RatNum& f) const
{
  SR_poly result;
  for (const auto& term : P)
  {
    auto finals_term = finals_for(scale(term.first,f));
    for (auto it = finals_term.begin(); not finals_term.at_end(it); ++it)
      result.add_term(std::move(it->first),term.second*it->second);
  }
  return result;
}

K_type_poly Rep_context::scale_0(const SR_poly& P) const
{
  K_type_poly result;
  for (auto it=P.begin(); it!=P.end(); ++it)
  { auto z=it->first; // take a copy for modification
    auto finals = finals_for(scale_0(z)); // a |simple_list| of K-type terms
    for (auto it=finals.begin(); not finals.at_end(it); ++it)
      result.add_term(std::move(it->first),Split_integer(it->second));
  }
  return result;
}

using sr_term = std::pair<StandardRepr,int>;
using sr_term_list = simple_list<sr_term>;

// convert |z| into increasing list of final parameters, maybe with multiplicity
sr_term_list Rep_context::finals_for(StandardRepr z) const
{
  const RootDatum& rd = root_datum();

  containers::queue<sr_term> to_do;
  to_do.emplace(std::move(z),1);

  sr_term_list result;
  do
  {
    KGBElt x = to_do.front().first.x();
    Weight lr = lambda_rho(to_do.front().first);
#ifndef NDEBUG
    auto height = to_do.front().first.height();
#endif
    RatWeight gamma = std::move(to_do.front().first.infinitesimal_char);
    auto coef = to_do.front().second; // always |1| or |-1|
    to_do.pop();

  restart:
    for (weyl::Generator s=0; s<rd.semisimple_rank(); ++s)
      // as |break| from loop is not available within |switch|, use |goto| below
    { auto eval = // morally evaluation coroot at |gamma|, but only sign matters
	rd.simpleCoroot(s).dot(gamma.numerator());
      if (eval>0)
	continue; // when strictly dominant, nothing to do for |s|
      switch (kgb().status(s,x))
      {
      case gradings::Status::ImaginaryCompact:
	if (eval==0)
	  goto drop; // singular imaginary compact |s|, parameter is zero
	rd.simple_reflect(s,lr,1); // $-\rho$-based reflection
	rd.simple_reflect(s,gamma.numerator());
	coef = -coef;
	goto restart;
      case gradings::Status::ImaginaryNoncompact:
	if (eval==0)
	  continue; // nothing to do for singular nci generator |s|
	{ // |eval<0|: reflect, and also add Cayley transform terms
	  KGBElt sx = kgb().cross(s,x);
	  KGBElt Cx = kgb().cayley(s,x);
	  StandardRepr t1 = sr_gamma(Cx,lr,gamma);
	  assert( t1.height() < height );
	  to_do.emplace(std::move(t1),coef);
	  if (sx==x) // then type 2 Cayley
	  {
	    StandardRepr t2 = sr_gamma(Cx,lr+rd.simpleRoot(s),gamma);
	    assert( t2.height() < height );
	    to_do.emplace(std::move(t2),coef);
	  }
	  x = sx; // after testing we can update |x| for nci cross action
	  rd.simple_reflect(s,lr,1); // $-\rho$-based reflection
	  rd.simple_reflect(s,gamma.numerator());
	  coef = -coef; // reflect, negate, and continue with modified values
	  goto restart;
	}
      case gradings::Status::Complex:
	if (eval==0 and not kgb().isDescent(s,x))
	  continue; // nothing to do for singular complex ascent
	// now we are either not dominant for |s|, or a complex ascent
	x = kgb().cross(s,x);
	rd.simple_reflect(s,lr,1); // $-\rho$-based reflection
	rd.simple_reflect(s,gamma.numerator());
	// keep |coef| unchanged here
	goto restart;
      case gradings::Status::Real:
	if (eval==0) // singular real root
	{ auto eval_lr = rd.simpleCoroot(s).dot(lr);
	  if (eval_lr%2 == 0) // whether non-parity
	    continue; // nothing to do for a (singular) real nonparity root
	  // now $\alpha_s$ is parity real root: replace by inverse Cayley(s)
	  // |kgb()| can distinguish type 1 and type 2
	  lr -= rd.simpleRoot(s)*((eval_lr+1)/2); // project to wall for |s|
	  assert( rd.simpleCoroot(s).dot(lr) == -1 );
	  const KGBEltPair Cxs = kgb().inverseCayley(s,x);
	  if (Cxs.second!=UndefKGB)
	    to_do.emplace(sr_gamma(Cxs.second,lr,gamma),coef);
	  to_do.emplace(sr_gamma(Cxs.first,lr,std::move(gamma)),coef);
	  goto drop; // we have rewritten |current|, don't contribute it
	} // (singular real root)
	// |x = kgb().cross(s,x)|; real roots act trivially on KGB elements
	rd.simple_reflect(s,lr); // $0$-based reflection of $\lambda-\rho$
	rd.simple_reflect(s,gamma.numerator());
	// keep |coef| unchanged here
	goto restart;
      } // |switch|
    } // |for(s)|

    // if loop terminates, then contribute modified, now final, parameter
    // do this while keeping the list |result| in increasing order
    {
      z = sr_gamma(x,lr,gamma); // temporarily reuse emptied parameter variable
      auto it = result.begin();
      while (not result.at_end(it))
	if (z < it->first)
	  ++it; // skip lower terms
	else if (it->first < z) // then we are looking at higher terms
	  break; // so break loop and insert before those higher terms
	else  // matching term; operate on coefficient
	{ if ((it->second += coef) == 0)
	    result.erase(it);
	  goto drop; // whether by coefficient update or erasure, we are done
	}
      result.insert(it,std::make_pair(std::move(z),coef));
    }

  drop: {} // when jumping here, proceed without contributing
  }
  while (not to_do.empty());
  return result;
} // |Rep_context::finals_for| a |StandardRepr|

// function to convert |finals_for| output to |SR_poly| for Atlas users
SR_poly Rep_context::expand_final (StandardRepr z) const
{
  auto terms = finals_for(std::move(z));
  SR_poly result;
  for (auto it=terms.begin(); not terms.at_end(it); ++it)
    result.add_term(std::move(it->first),Split_integer(it->second));
  return result;
} // |Rep_context::expand_final|

deformation_unit::deformation_unit
  (Rep_table& rt, const StandardRepr& sr, bool twisted)
    : sample(sr)
    , lowest_K_types(), def_contrib(), LKTs_twisted(), def_contrib_twisted()
    , rc(rt), status(twisted ? 0x4 : 0)
  {
    set_LKTs(rt);
  }
deformation_unit::deformation_unit
  (Rep_table& rt, StandardRepr&& sr, bool twisted)
  : sample(std::move(sr))
  , lowest_K_types(), def_contrib(), LKTs_twisted(), def_contrib_twisted()
  , rc(rt), status(twisted ? 0x4 : 0)
  {
    set_LKTs(rt);
  }


bool deformation_unit::operator!=(const deformation_unit& another) const
{
  if (sample.x()!=another.sample.x() or
      sample.height()!=another.sample.height() or
      sample.y().data()!=another.sample.y().data())
    return true; // easy tests for difference

  auto& i_tab = rc.involution_table();
  const auto& kgb = rc.kgb();
  InvolutionNbr inv_nr = kgb.inv_nr(sample.x());

  {
    const int_Matrix& theta = i_tab.matrix(inv_nr);
    const auto gamma_diff_num =
      (sample.gamma()-another.sample.gamma()).numerator();
    if (not (theta*gamma_diff_num+gamma_diff_num).is_zero())
      return true; // difference in the free part of $\lambda$ spotted
  }

  const auto& rd = rc.root_datum();
  const auto& g0=sample.gamma();
  const auto& g1=another.sample.gamma();
  const auto& num0 = g0.numerator();
  const auto& num1 = g1.numerator();
  const auto d0 = g0.denominator(), d1 = g1.denominator(); // convert to signed

  { RootNbrSet complex_posroots = rd.posroot_set() & i_tab.complex_roots(inv_nr);
    for (auto it=complex_posroots.begin(); it(); ++it)
      if (i_tab.complex_is_descent(inv_nr,*it))
	if (arithmetic::divide(rd.coroot(*it).dot(num0),d0) !=
	    arithmetic::divide(rd.coroot(*it).dot(num1),d1))
	  return true; // distinct integer part of evaluation poscoroot found
  }
  {
    const RootNbrSet real_posroots = rd.posroot_set() & i_tab.real_roots(inv_nr);
    auto lambda_rho_real2 =
      rc.lambda_rho(sample)*2-rd.twoRho(rd.posroot_set()^real_posroots);
    for (auto it=real_posroots.begin(); it(); ++it)
    {
      const auto& alpha_v= rd.coroot(*it);
      if (alpha_v.dot(lambda_rho_real2)%4!=0) // whether parity at |gamma==0|
      { // when parity at 0, compare integer quotients of evaluations by 2
	if (arithmetic::divide(alpha_v.dot(num0),2*d0) !=
	    arithmetic::divide(alpha_v.dot(num1),2*d1))
	  return true; // distinct integer part of evaluation on poscoroot found
      }
      else // nonparity at 0, so shift division cut-off by 1
	if (arithmetic::divide(alpha_v.dot(num0)+d0,2*d0) !=
	    arithmetic::divide(alpha_v.dot(num1)+d1,2*d1))
	  return true; // distinct integer part of evaluation on poscoroot found
    }
  }

  return false; // if no differences detected, consider |another| as equivalent
} // |deformation_unit::operator!=|

size_t deformation_unit::hashCode(size_t modulus) const
{
  auto& i_tab = rc.involution_table();
  const auto& kgb = rc.kgb();
  InvolutionNbr inv_nr = kgb.inv_nr(sample.x());

  size_t hash = 17*sample.x() + 89*sample.y().data().to_ulong();
  const int_Matrix& theta = i_tab.matrix(inv_nr);
  const auto& g = sample.gamma();
  const auto& num = g.numerator();
  const auto denom = g.denominator();
  // take into account free part of $\lambda$
  for (auto c : (theta*num+num)/denom) // over temporary |arithmetic::Numer_t|
    hash = 21*hash + c;

  const auto& rd = rc.root_datum();
  { RootNbrSet complex_posroots = rd.posroot_set() & i_tab.complex_roots(inv_nr);
    for (auto it=complex_posroots.begin(); it(); ++it)
      if (i_tab.complex_is_descent(inv_nr,*it))
	hash = 5*hash + arithmetic::divide(rd.coroot(*it).dot(num),denom);
  }
  {
    const RootNbrSet real_posroots = rd.posroot_set() & i_tab.real_roots(inv_nr);
    auto lambda_rho_real2 =
      rc.lambda_rho(sample)*2-rd.twoRho(rd.posroot_set()^real_posroots);
    for (auto it=real_posroots.begin(); it(); ++it)
    {
      const auto& alpha_v= rd.coroot(*it);
      const auto shift = alpha_v.dot(lambda_rho_real2)%4==0 ? denom : 0;
      hash = 7*hash + arithmetic::divide(alpha_v.dot(num)+shift,2*denom);
    }
  }

  return hash&(modulus-1);
} // |deformation_unit::hashCode|

void deformation_unit::set_LKTs(Rep_table& rt)
{
  auto finals = rc.finals_for(rc.scale_0(sample));
  KT_nr_pol::poly LKTs; LKTs.reserve(length(finals));
  for (auto it=finals.begin(); not finals.at_end(it); ++it)
    LKTs.emplace_back(rt.match(std::move(it->first)),it->second);
  lowest_K_types = KT_nr_pol(std::move(LKTs),true);
}


//			  |block_modifier| methods

/* When |b| was custom built for a parameter (no looking up), the modifications
   due to our storing blocks at fundamental alcove only are not needed. So that
   we can nonetheless use functions that want to apply such transformations,
   this constructor sets the modifier so that they will be no-ops.
*/
block_modifier::block_modifier (const common_block& b)
  : shift(RatWeight(b.root_datum().rank()))
  , w()
  , simp_int(b.simply_ints())
  , simple_pi(b.rank(),1)
{
}


//				|Rep_table| methods


Rep_table::Rep_table(RealReductiveGroup &G)
: Rep_context(G)
, pool(), alcove_hash(pool)
, reduced_pool(), reduced_hash(reduced_pool)
, K_type_pool(), K_type_hash(K_type_pool)
, KL_poly_pool{KLPol(),KLPol(KLCoeff(1))}, KL_poly_hash(KL_poly_pool)
, poly_pool{ext_kl::Pol(0),ext_kl::Pol(1)}, poly_hash(poly_pool)
, block_list(), place()
, KTF_table()
{}
Rep_table::~Rep_table() = default;

#if !block_at_FA
/* Add a full block, while taking care to absorb any existing contained partial
   blocks.
   A more complicated "partial block" function |add_block_below| is defined below
*/
void Rep_table::add_block (const StandardReprMod& srm, const locator& loc)
{
  sl_list<located_block> singleton; // we must use this temporary singleton
#if 0
  { // this code shows our intention but will not compile:
    common_context ctxt(*this,loc);
    singleton.emplace_back(common_block(ctxt,srm),loc);
    // that fails because no |std::pair| constructor matches
  }
  auto& block = singleton.front().first; // pick up reference to moved block
#else // so instead we shall construct the block directly into the pair
  auto& block = // reference to block constructed here
    singleton.emplace_back // build full block in place
    (std::piecewise_construct, // indicates constructiion, not passing, of args
     std::tuple<const common_context&,const StandardReprMod&>
     (common_context(*this,loc),srm), // arguments of full |common_block| ctor
     std::tuple<const locator&>(loc) // single |locator&| argument
    )->first;
#endif

  // record current boundary of "old" |place| values, before adding any
  const size_t place_limit = place.size();

  sl_list<sub_triple> sub_blocks;
  for (BlockElt z=0; z<block.size(); ++z)
    append_block_containing // defined below
      (block.representative(z),place_limit,loc, sub_blocks);

  swallow_then_append_singleton // defined below
    (sub_blocks,loc, std::move(singleton));
}// |Rep_table::add_block|
#endif

void Rep_table::add_block_FA
  (const StandardReprMod& srm, TwoRankFlags integrality)
{ // |integrality| is just provided as aid, but it can be deduced from |srm|:
#ifndef NDEBUG
  { TwoRankFlags integr;
    const RootDatum& rd = root_datum();
    const auto& glnum = srm.gamma_lambda().numerator();
    const auto& glden = srm.gamma_lambda().denominator();

    unsigned int i=0;
    for (RootNbr alpha : rd.fundamental_alcove_walls())
    {
      if (glnum.dot(root_datum().coroot(alpha))%glden==0)
        integr.set(i);
      ++i;
    }
    assert(integr==integrality);
  }
#endif

  const locator loc = // this one remains with |loc.w| identity
    inner_class().record_integrality(integrality);
  sl_list<located_block> singleton; // we must use this temporary singleton
  auto& block = // reference to block constructed here
    singleton.emplace_back // build full block in place
    (std::piecewise_construct, // indicates construction, not passing, of args
     std::tuple<const common_context&,const StandardReprMod&>
     (common_context(*this,loc),srm), // arguments of full |common_block| ctor
     std::tuple<const locator&>(loc) // single |locator&| argument
    )->first;

  // record current boundary of "old" |place| values, before adding any
  const size_t place_limit = place.size();

  sl_list<sub_triple> sub_blocks;
  for (BlockElt z=0; z<block.size(); ++z)
    append_block_containing // defined below
      (block.representative(z),place_limit,loc, sub_blocks);

  swallow_then_append_singleton // defined below
    (sub_blocks,loc, std::move(singleton));
}// |Rep_table::add_block_FA|


using Mod_hash_tp = HashTable<StandardReprMod,BlockElt>;

// an auxialry structure needed to hash |unsigned long| to shorter |BlockElt|
struct ulong_entry
{ unsigned long val;
  ulong_entry(unsigned long n) : val(n) {}
  typedef std::vector<ulong_entry> Pooltype;
  bool operator != (ulong_entry x) const { return val!=x.val;  }
  size_t hashCode(size_t modulus) const { return (5*val)&(modulus-1); }
};


//	|Rep_table| helper class |Bruhat_generator|, and its methods

class Rep_table::Bruhat_generator
{
  const common_context& ctxt;
  StandardReprMod::Pooltype pool;
  Mod_hash_tp mod_hash; // Bruhat interval will be stored here
  std::vector<simple_list<BlockElt> > predecessors;
public:
  Bruhat_generator (const common_context& ctxt)
    : ctxt(ctxt)
    , pool(), mod_hash(pool) // create empty hash table at construction
    , predecessors()
  {}

  bool in_interval (const StandardReprMod& srm) const
  { return mod_hash.find(srm)!=mod_hash.empty; }
  const simple_list<BlockElt>& covered(BlockElt n) const
  { return predecessors.at(n); }

  BlockElt match(const StandardReprMod& srm) { return mod_hash.match(srm); }
  const StandardReprMod& elt(BlockElt i) const { return pool[i]; }

  const std::vector<StandardReprMod>& listing() const & { return pool; }
  std::vector<StandardReprMod> listing() && { return std::move(pool); }

  // compute |predecessors| up to |srm|
  void block_below(const StandardReprMod& srm);
}; // |class Rep_table::Bruhat_generator|


void Rep_table::Bruhat_generator::block_below (const StandardReprMod& srm)
{
  if (mod_hash.find(srm)!=mod_hash.empty) // then |srm| was seen earlier
    return; // nothing new

  const auto rank = ctxt.subsys().rank();
  sl_list<BlockElt> pred; // list of elements covered by z
  // invariant: |block_below| has been called for every element in |pred|

  weyl::Generator s; // a complex or real type 1 descent to be found, if exists
  for (s=0; s<rank; ++s)
  {
    std::pair<gradings::Status::Value,bool> stat=ctxt.status(s,srm.x());
    if (not stat.second) // whether (re or nci) type 1, or if complex: descent
      continue; // ignore imaginary, complex ascent or real not type 1
    if (stat.first==gradings::Status::Complex)
    { // complex descent
      const StandardReprMod sz = ctxt.cross(s,srm);
      block_below(sz); // recursion
      pred.push_back(mod_hash.find(sz)); // |mod_hash.find| after |block_below|
      break; // we shall add $s$-ascents of predecessors of |sz| below
    }
    else if (stat.first==gradings::Status::Real // "type 1" was ensured above
	     and ctxt.is_parity(s,srm)) // but parity condition needs more detail
    { // now |z| has a type 1 real descent at |s|
      const StandardReprMod sz0 = ctxt.down_Cayley(s,srm);
      const StandardReprMod sz1 = ctxt.cross(s,sz0);
      block_below(sz0); // recursion
      block_below(sz1); // recursion
      pred.push_back(mod_hash.find(sz0)); // |mod_hash.find| after |block_below|
      pred.push_back(mod_hash.find(sz1));
      break; // we shall add $s$-ascents of predecessors of |sz_inx| below
    } // |if (real type 1)|

  } // |for (s)|

  // if above loop performed a |break| it found complex or real type 1 descent
  if (s==rank) // otherwise, the only descents are real type 2, if any
  {
    while (s-->0) // we reverse the loop just because |s==rank| already
      if (ctxt.status(s,srm.x()).first==gradings::Status::Real and
	  ctxt.is_parity(s,srm))
      {
	const auto sz = ctxt.down_Cayley(s,srm);
	block_below(sz); // recursion
	pred.push_back(mod_hash.find(sz));
      }
  }
  else // a complex or real type 1 descent |sz==pred.front()| for |s| was found
  { // add |s|-ascents for elements covered by |sz|
    const auto pred_sz = predecessors.at(pred.front());
    for (auto it = pred_sz.begin(); not pred.at_end(it); ++it)
    {
      const BlockElt p = *it; // sequence number of a predecessor of |sz|
      const StandardReprMod& zp = mod_hash[p];
      std::pair<gradings::Status::Value,bool> stat = ctxt.status(s,zp.x());
      switch (stat.first)
      {
      case gradings::Status::Real: case gradings::Status::ImaginaryCompact:
	break; // nothing to do without ascent
      case gradings::Status::Complex:
	if (not stat.second) // complex ascent
	{
	  const StandardReprMod szp = ctxt.cross(s,zp);
	  block_below(szp); // recursion
	  pred.push_back(mod_hash.find(szp));
	} // |if(complex ascent)
	break;
      case gradings::Status::ImaginaryNoncompact:
	{
	  const StandardReprMod szp = ctxt.up_Cayley(s,zp);
	  block_below(szp); // recursion
	  pred.push_back(mod_hash.find(szp));
	  if (not stat.second) // then nci type 2
	  {
	    const StandardReprMod szp1 = ctxt.cross(s,szp);
	    block_below(szp1); // recursion
	    pred.push_back(mod_hash.find(szp1));
	  }
	}
	break;
      } // |switch(status(s,conj_x))|
    } // |for (it)|
  } // |if (s<rank)|

  const auto h = mod_hash.match(srm); // now generate sequence number for |srm|
  assert(h==predecessors.size()); ndebug_use(h);
  predecessors.push_back(pred.undress()); // store |pred| at |h|
} // |Rep_table::Bruhat_generator::block_below|

std::vector<StandardReprMod> Rep_table::Bruhat_below
  (const common_context& ctxt, const StandardReprMod& init) const
{
  Bruhat_generator gen(ctxt); // object to help generating Bruhat interval
  gen.block_below(init); // generate Bruhat interval below |srm|
  return std::move(gen).listing();
} // |Rep_table::Bruhat_below|

// A structure used in |Rep_table::add_block_below| and |Rep_table::add_block|
// For each sub_block, record |block| pointer, entry element, |block_modifier|
// DO NOT record iterator into |block_list| which might get invalidated,
// access of iterator to |bp| through |place[h]| will be checked and corrected
struct sub_triple {
  common_block* bp; unsigned long h; block_modifier bm;
  sub_triple(common_block* bp, unsigned long h, block_modifier&& bm)
    : bp(bp),h(h),bm(std::move(bm)) {}
};

#if block_at_FA
void Rep_table::add_block_FA_below
  (const StandardReprMod& srm, BitMap* subset, TwoRankFlags integrality)
#else
blocks::common_block& Rep_table::add_block_below
  (const StandardReprMod& srm, BitMap* subset, const locator& loc)
#endif
{
#if block_at_FA
  const locator loc = // this one remains with |loc.w| identity
    inner_class().record_integrality(integrality);
#endif
  common_context ctxt(*this,loc);
  Bruhat_generator gen(ctxt); // object to help generating Bruhat interval
  gen.block_below(srm); // generate Bruhat interval below |srm| into |pool|

  // traverse elements in new interval and collect known blocks containing any
  const size_t place_limit = place.size(); // record this before the loop runs
  sl_list<sub_triple> sub_blocks;
  for (const StandardReprMod& elt : gen.listing()) // interval just generated
    append_block_containing(elt,place_limit,loc, sub_blocks); // defined below

  // adapt elements for all |sub_blocks|, and extend |pool| if necessary
  const size_t limit = gen.listing().size(); // the generated Bruhat interval
  for (const auto& sub : sub_blocks)
    for (BlockElt z=0; z<sub.bp->size(); ++z)
    { StandardReprMod rep = sub.bp->representative(z);
      shift(sub.bm.shift,rep);
      transform<false>(sub.bm.w,rep); // transform towards our new block
      gen.match(rep); // if new, add it to |pool|, beyond the |limit| marker
    }

  // a |located_block| is a |std::pair| of a |common_block| and a |locator|
  sl_list<located_block> temp; // must use temporary singleton
  auto& block = temp.emplace_back // construct partial block and get a reference
    // what follows constructs the |std::pair| from freshly constructed parts
    (std::piecewise_construct // signal that tuples unwrap to constructor args
     ,std::tuple<const common_context&,std::vector<StandardReprMod>>
     (ctxt,gen.listing()) // arguments of partial |common_block| constructor
     // note that vector is copied (to be sorted in ctor); |gen| is unchanged
    ,std::tuple<const locator&>(loc) // |locator| copy constructor
    )->first;

  *subset=BitMap(block.size()); // this bitmap will be exported via |subset|
  sl_list<std::pair<BlockElt,BlockEltList> > partial_Hasse_diagram;
  for (unsigned int i=0; i<limit; ++i)
  {
    BlockElt i_z = block.lookup(gen.elt(i)); // index of element |i| in new block
    subset->insert(i_z); // mark |z| as element ot the Bruhat interval
    const simple_list<BlockElt>& covered = gen.covered(i);

    BlockEltList row; // we will convert |covered| into this |row|
    row.reserve(containers::length(covered));
    for (auto it=covered.begin(); not covered.at_end(it); ++it)
    {
      const BlockElt y = block.lookup(gen.elt(*it)); // get relative number
      assert(y!=UndefBlock);
      row.push_back(y); // store covering relation in |Hasse_diagram|
    }
    partial_Hasse_diagram.emplace_back(i_z,row);
  }

  block.set_Bruhat(std::move(partial_Hasse_diagram));
  // remainder of Hasse diagram will be imported from swallowed sub-blocks

  swallow_then_append_singleton // defined below
    (sub_blocks,loc, std::move(temp));
#if !block_at_FA
  return block;
#endif
} // |Rep_table::add_block_FA_below|


/* Ensure the reduced hash code of |elt| is known in |place|, but if that was
   already the case, append block of |elt| to |sub_blocks| (unless it is already
   on the list).
*/
void Rep_table::append_block_containing
  (const StandardReprMod& elt, size_t place_limit, locator block_loc,
   sl_list<sub_triple>& sub_blocks)
{
#if block_at_FA
  StandardReprMod tmp = elt;
  auto h = reduced_hash.match(Reduced_param::reduce_FA(*this,tmp,block_loc));
#else
  auto h = reduced_hash.match(Reduced_param::co_reduce(*this,elt,block_loc));
#endif
  if (h==place.size()) // block element has new reduced hash value
    place.emplace_back(bl_it(),-1); // create slot; both fields filled later
  else if (h<place_limit) // then a similar parameter was known
  { // record block pointer and offset of |elt| from its buddy in |sub_blocks|
    common_block* sub = &place[h].first->first;
    auto hit = [sub] (const sub_triple& tri)->bool { return tri.bp==sub; };
    if (std::none_of(sub_blocks.begin(),sub_blocks.end(),hit))
    { // now we must actually add a block to |sub_blocks|
      const locator& sub_loc = place[h].first->second; // attitude of |sub|
      block_modifier bm =
	make_relative_to(sub->representative(place[h].second),sub_loc,
			 elt,std::move(block_loc));
      assert(sub->is_integral_orthogonal(bm.shift));
      sub_blocks.emplace_back(sub,h,std::move(bm));
    }
  }
} // |Rep_table::append_block_containing|

// after incorporating data from |subs|, append the |tail| singleton to
// |this->block_list|, and extend |place| table for any new block elements
void Rep_table::swallow_then_append_singleton
  (const sl_list<sub_triple>& subs, const locator& loc,
   sl_list<located_block>&& tail)
{
#if block_at_FA
  assert(loc.w==WeylElt());
#endif
  assert(tail.size()==1);
  common_block& block = tail.front().first;

  // swallow |subs|, and remove them from |block_list| array using |block_erase|
  for (const auto& sub : subs) // swallow sub-blocks
  {
    auto& sub_block = *sub.bp;
    BlockEltList embed; embed.reserve(sub_block.size()); // translation array
    for (BlockElt z=0; z<sub_block.size(); ++z)
    {
      StandardReprMod rep = sub.bp->representative(z);
      shift(sub.bm.shift,rep); // apply initial shift to |rep|
      transform<false>(sub.bm.w,rep); // transform towards our new block
      const BlockElt z_rel = block.lookup(rep);
      assert(z_rel!=UndefBlock); // our block is full, lookup should work
      embed.push_back(z_rel); // record the number of the block element found
    }

    block.swallow // incorporate the stored information for |sub_block|
      (std::move(sub_block), sub.bm,embed, &KL_poly_hash,&poly_hash);
    block_erase(place[sub.h].first); // remove |sub| while correcting iterators
  }

/* Only after the |block_erase| upheavals are past is linking in the new block
   safe. Also, it can only go to the end of the list, so as to not invalidate
   any iterators in the list
*/
  const auto new_block_it=block_list.end(); // this will point to new block
  block_list.splice(new_block_it,tail,tail.begin()); // link in |block| at end

  // now make sure for all |elements| that |place| fields are set for new block
  for (BlockElt z=block.size(); z-->0; )
  { // by using reverse iteration, least elt with same |h| defines |place[h]|
#ifndef NDEBUG
    { const auto& gamlam = block.representative(z).gamma_lambda();
      for (RootNbr alpha : block.simply_ints())
	gamlam.dot(root_datum().coroot(alpha)); // asserts it is integral
    }
#endif
#if block_at_FA
    StandardReprMod tmp = block.representative(z);
    auto rp =
      Reduced_param::reduce_FA(*this,tmp,loc);
#else
    auto rp =
      Reduced_param::co_reduce(*this,block.representative(z),loc);
#endif
    auto h = reduced_hash.find(rp);
    assert(h!=reduced_hash.empty);
    place[h] = std::make_pair(new_block_it,z);
  }
} // |Rep_table::swallow_blocks_and_append|

// erase node in |block_list| after |pos|, avoiding dangling iterators in |place|
void Rep_table::block_erase (bl_it pos)
{ /* since |sl_list<..>| iterators are attached to node in the list preceding the
     one where dereferencing the iterator will lead, erasing at |pos| will
     invalidate iterators accessing the next node (if any), which can be found
     from elements in the block of that next node; their iterators must be
     replaced by |pos|, which itself remains a valid iterator after erasure.
   */
  assert (not block_list.at_end(pos));
  const auto next_pos = std::next(pos); // this iterator will become invalid
  if (not block_list.at_end(next_pos))
  { // then make sure in |place| instances of |next_pos| are replaced by |pos|
#if 0 // place indices could be found from |block| below, but no longer possible
    const auto& block = next_pos->first; // its elements would link to |next_pos|
    for (BlockElt z=0; z<block.size(); ++z)
    {
      auto seq = find_reduced_hash(block.representative(z)); // now invalid
      assert(seq<place.size()); // all elements in |block_list| must have |place|
      if (place[seq].first==next_pos) // could be false if |block| was swallowed
	place[seq].first=pos; // replace iterator that is about to be invalidated
    }
#else // so we instead just run through all entries in |place| to check
    for (auto& entry : place)
      if (entry.first==next_pos)
	entry.first=pos;
#endif
  }
  block_list.erase(pos);
} // |Rep_table::block_erase|

blocks::common_block& Rep_table::lookup_full_block
  (const StandardRepr& sr,BlockElt& which, block_modifier& bm)
{
  assert(is_dominant(sr));
  const auto srm = StandardReprMod::mod_reduce(*this,sr); // modulo $X^*$
#if block_at_FA
  WeylWord ww;
  TwoRankFlags integrality = // a descriptor of a fundamental alcove facet
    weyl::FA_integral_system(root_datum(),sr.gamma(),ww);
  locator loc = inner_class().record_integrality(integrality);
  extend(ww,loc); // now |loc.w| moves FA facet to original (non FA) facet

  auto srm_image = srm; // copy that will be move to have a FA integral system
  auto rp = // a value only used for hashing block elements up to W-equivalence
    Reduced_param::reduce_FA(*this,srm_image,loc);
#else
  locator loc;
  auto rp = // a value only used for hashing block elements up to W-equivalence
    Reduced_param::reduce(*this,srm,sr.gamma(),loc); // sets |loc|, leaves |srm|
#endif
  auto h = reduced_hash.find(rp);
  if (h==reduced_hash.empty or not place[h].first->first.is_full())
  { // now first generate and add a new full block (swallowing any older ones)
#if block_at_FA
    add_block_FA(srm_image,integrality); // this stores the block in |place|
#else
    add_block(srm,loc); // this stores the block and locator in |place|
#endif
    h = reduced_hash.find(rp); // block containing |srm| is now present
    assert(h<place.size());
  }
  auto& block_loc = *place[h].first;
  which = place[h].second;
  auto& block = block_loc.first;
  assert(block.is_full());
  auto stored_srm = block.representative(which);
  bm = make_relative_to(stored_srm,block_loc.second, srm,std::move(loc));
  return block;
} // |Rep_table::lookup_full_block|

blocks::common_block& Rep_table::lookup
  (const StandardRepr& sr,BlockElt& which, block_modifier& bm)
{
  assert(is_dominant(sr));
  auto srm = StandardReprMod::mod_reduce(*this,sr); // modulo $X^*$
#if block_at_FA
  WeylWord ww;
  TwoRankFlags integrality = // a descriptor of a fundamental alcove facet
    weyl::FA_integral_system(root_datum(),sr.gamma(),ww);
  locator loc = inner_class().record_integrality(integrality);
  extend(ww,loc); // now |loc.w| moves FA facet to original (non FA) facet

  auto srm_image = srm; // copy that will be move to have a FA integral system
  auto rp = // a value only used for hashing block elements up to W-equivalence
    Reduced_param::reduce_FA(*this,srm_image,loc);
#else
  locator loc;
  auto rp = Reduced_param::reduce(*this,srm,sr.gamma(),loc); // sets |loc|
#endif

  assert(reduced_hash.size()==place.size()); // should be in sync at this point
  auto h = reduced_hash.find(rp); // look up modulo $X^*+integral^\perp$
  if (h==reduced_hash.empty)
  { // now first generate and add a new full block (swallowing any older ones)
    BitMap subset;
#if block_at_FA
    add_block_FA_below(srm_image,&subset,integrality); // this stores the block
#else
    add_block_below(srm,&subset,loc);
#endif
    which = last(subset);
    h = reduced_hash.find(rp); // block containing |srm| is now present
    assert(h<place.size());
  }
  auto& block_loc = *place[h].first;
  auto& block = block_loc.first;
  auto stored_srm = block.representative(which = place[h].second);
  bm = make_relative_to(stored_srm,block_loc.second, srm,std::move(loc));
  return block; // use block of related |StandardReprMod| as ours
} // |Rep_table::lookup|

/* In the following type the second component is a multiplicity so we are
   dealing with a sparse representation of polynomials with |BlockElt|
   exponents. This is intended for the expansion of non-final elements into
   final ones; we expect few, relative to the block size, terms per polynomial
*/
using BlockElt_term =  std::pair<BlockElt,int>;
using BlockElt_pol = sl_list<BlockElt_term>;

// addition of polynomials whose elements are sorted by increasing |BlockElt|
BlockElt_pol combine (BlockElt_pol a, BlockElt_pol b) // by value
{ a.merge(std::move(b), // comparison of |BlockElt_term| values:
	  [](const BlockElt_term& x, const BlockElt_term& y)
	    { return x.first<y.first; });
  // now any like terms are neigbours, combine them whenever this occurs
  for (auto it=a.begin(); not a.at_end(it); ++it)
  {
    auto it1=std::next(it);
    if (not a.at_end(it1) and it->first==it1->first)
    {
      it->second += it1->second; // accumulate towards first ot the terms
      a.erase(it1); // then erase the second; next |++it| correctly executes
    }
  }
  return a;
}

BlockElt_pol flip (int sign, BlockElt_pol list) // by value
{ if (sign!=1)
    for (auto& p : list)
      p.second *= sign;
  return list;
}

/*
  Expand block elements up to and including |y| into final ones for the
  |singular| system, for |common_block| (no twist is involved in expansion)
*/
std::vector<BlockElt_pol> contributions
  (Block_base& block, RankFlags singular, BlockElt y)
{
  std::vector<BlockElt_pol> result(y+1); // initally every |result[z]| is empty
  for (BlockElt z=0; z<=y; ++z) // compute in |result[z]| the finals for |z|
  {
    const DescentStatus& desc=block.descent(z);
    auto it=singular.begin(); // iterate over singular |weyl::Generator|s
    for ( ; it(); ++it)
      if (DescentStatus::isDescent(desc[*it])) // then |z| is not final
      {
	switch (desc[*it])
	{
	case DescentStatus::ComplexDescent:
	  result[z]=result[block.cross(*it,z)]; // copy from unique descent
	  break;
	case DescentStatus::RealTypeII:
	  result[z]=result[block.inverseCayley(*it,z).first]; // unique descent
	  break;
	case descents::DescentStatus::RealTypeI:
	  {
	    BlockEltPair iC=block.inverseCayley(*it,z);
	    result[z]= combine(result[iC.first],result[iC.second]);
	  }
	default:
	  break; // leave |result[z]| empty in |ImaginaryCompact| case
	}
	// having found one singular descent, we ignore any other ones
	break; // not final, |break| effectively |continue|s outer loop on |z|
      } // loop over singular descent generators
    if (not it()) // then previous loop ran to completion
      result[z].emplace_front(z,1); // record singleton contribution to ourselves
    // the fact that |result[z].front().first==z| also identifies |z| as "final"
  } // |for(z)|
  return result;
} // |contributions|


// Expand block elements up to |y| into final ones for |singular| system.
// Being for an |ext_block|, the expansion involves signs (twisted case)
std::vector<BlockElt_pol> contributions
  (const ext_block::ext_block& eblock, RankFlags singular_orbits,
   BlockElt y) // where to stop computing contributions
{
  std::vector<BlockElt_pol> result(y+1); // each|result[z]| is initially empty
  for (BlockElt z=0; z<=y; ++z)
  {
    auto s = eblock.first_descent_among(singular_orbits,z);
    if (s==eblock.rank()) // then this is an extended final element
      result[z].emplace_front(z,1); // record unit contribution to ourselves
    else
    {
      auto type=eblock.descent_type(s,z);
      if (is_like_compact(type))
	continue; // no descents, |z| represents zero; leave |result[z]| empty
      int sign = eblock.l(z,eblock.some_scent(s,z)) // true link length change
	==2 ? -1 : 1; // due to October surprise
      if (has_double_image(type)) // 1r1f, 2r11
      { auto pair = eblock.Cayleys(s,z);
	result[z] = combine
	  ( flip(sign*eblock.epsilon(s,pair.first,z),result[pair.first]),
	    flip(sign*eblock.epsilon(s,pair.second,z),result[pair.second]));
      }
      else
      { auto x = eblock.some_scent(s,z);
	result[z] = flip(sign*eblock.epsilon(s,x,z),result[x]);
      }
    }
  }
  return result;
} // |contributions|, extended block


// a function trying to take advantage of a height bound; its milage varies
sl_list<SR_poly::value_type> Rep_table::block_deformation_to_height
  (const StandardRepr& p, SR_poly& queue, level height_bound)
// we assume that |queue| contains no terms of height exceeding |height_bound|
{
  assert(is_dominant(p));
  BlockElt start; block_modifier bm;
  const auto& gamma = p.gamma();
  auto& block = lookup_full_block(p,start,bm);
  kl::KL_table& KL_Q_tab // table of KL $Q$-polynomials; empty table first time
    = block.dual_KL_tab(&KL_poly_hash); // share the |block| polynomial pool

  // record heights for the block, and extract block terms from |queue|
  std::vector<level> heights(block.size());
  BitMap retained(block.size());
  level low_mark = height_bound+1; // to be lowest height of any term in |queue|
  sl_list<SR_poly::value_type> result;
  // where that |value_type| is |std::pair<const StandardRepr,Split_integer>|
  for (BlockElt z=0; z<block.size(); ++z)
  { StandardRepr q = sr(block.representative(z),bm,gamma);
    if (retained.set_to(z,((heights[z]=q.height()) <= height_bound)))
    {
      KL_Q_tab.unplug_hole(block.size()-1-z); // interested in this parameter
      auto it = queue.find(q);
      if (it==queue.end()) // then ensure a term for any |retained| is present
	result.emplace_back(std::move(q),Split_integer(0));
      else
      {
	if (q.height()<low_mark)
	  low_mark = q.height();
	result.emplace_back(std::move(q),it->second); // push |(q,queue[q])|
	queue.erase(it); // and remove that term it from the |queue|
      }
    }
    else
      KL_Q_tab.plug_hole(block.size()-1-z); // not interested in this parameter
  }
  KL_Q_tab.fill(); // fill whole table; we might go beyond |size()-1-start|

  const RankFlags singular = block.singular(bm,gamma); // singular simple coroots
  auto it = result.begin();
  for (BlockElt z : retained) // run over block elements recorded in |result|
    // now |it->first == sr(block.representative(z),bm,gamma)|
    { if (heights[z]>=low_mark and block.survives(z,singular))
	++it; // leave survivors at |gamma|
      else
      { assert(it->second.is_zero()); // |queue| cannot have non final parameter
	retained.remove(z);
	result.erase(it); // drop term; |it| now points to next term
      }
    }
  result.reverse(); // we shall need to traverse elements downwards in |block|

  // viewed from |block|, the |KL_Q_tab| is lower triangular
  // build its transpose, restricted to |retained|, and evaluated at $q=-1$

  int_Matrix Q_mat (retained.size()); // initialise to identity matrix
  { // Since |KL_Q_tab| shares full polynomial pool, DO NOT tablulate all their
    // evaluations. Don't bother even to memoize; juste recompute for each $i,j$
    unsigned int i=0,j;
    unsigned int const top=block.size()-1;
    for (auto it=retained.begin(); it(); ++it,++i)
      for (auto jt=(j=i+1,std::next(it)); jt(); ++jt,++j)
      { int val = 0;
	const auto& entry = KL_Q_tab.KL_pol(top-*jt,top-*it);
	for (unsigned d=entry.size(); d-->0;) // Horner evaluate |entry| at -1
	  val = static_cast<int>(entry[d])-val;
	Q_mat(i,j) = val;
      }
  }

  int_Matrix signed_P = inverse_upper_triangular(Q_mat);
  BitMap odd_length(signed_P.n_rows());
  { unsigned int i=0;
    for (const BlockElt z : retained)
      odd_length.set_to(i++,block.length(z)%2!=0);
  }
  const BitMap even_length = ~odd_length;

  matrix::Vector<Split_integer> coef(signed_P.n_rows()); // working array
  auto pos = result.size()-1; // distance from |it| to final element of |result|
  for (auto it=result.begin(); not result.at_end(it); ++it,--pos)
    if (not it->second.is_zero())
    { // incorporate deformation terms from |*it|
      std::fill(&coef[0],&coef[pos],Split_integer(0)); // clear range to be used
    /* compute into |coef| the matrix product of extracted columns of |signed_P|
       up to |pos| and with parity opposite it, with vector extracted from
       column |pos| of |Q_mat| at the corresponding (row) positions  */
      for (auto j : // values with opposite bit as |pos| in |odd_length|
	     (odd_length.isMember(pos) ? even_length : odd_length))
      { if (j>=pos)
	  break;
	for (unsigned i=0; i<=j; ++i)
	  coef[i] += signed_P(i,j)*Q_mat(j,pos);
      }
      { // now add contributions computed in |coef| to |result| beyond |it|
	auto our_orient = orientation_number(it->first);
	auto j = pos-1;
	for (auto jt = std::next(it); not result.at_end(jt); ++jt,--j)
	{ coef[j] *= it->second;
	  auto diff = our_orient - orientation_number(jt->first);
	  assert(diff%2==0);
	  coef[j].times_1_s();
	  if (diff%4!=0)
	    coef[j].times_s(); // equivalently |coef[j].negate|
	  jt->second += coef[j]; // deformation contribution within block
	}
      }
  }

  return result;
} // |Rep_table::block_deformation_to_height|

// compute and return sum of KL polynomials at $s$ for final parameter |sr|
SR_poly Rep_table::KL_column_at_s(const StandardRepr& sr)
{
  assert(is_final(sr));

  BlockElt z; block_modifier bm;
  auto& block = lookup(sr,z,bm);
  assert((involution_table().matrix(kgb().inv_nr(block.x(z)))*bm.shift+bm.shift)
	 .is_zero());

  const auto& gamma=sr.gamma();
  std::vector<BlockElt_pol> contrib =
    contributions(block,block.singular(bm,gamma),z);
  assert(contrib.size()==z+1 and contrib[z].front().first==z);

  const kl::KL_table& kl_tab =
    block.KL_tab(&KL_poly_hash,z+1); // fill silently up to |z|

  SR_poly result;
  auto z_length=block.length(z);
  for (BlockElt x=z+1; x-->0; )
  {
    const kl::KLPol& pol = kl_tab.KL_pol(x,z); // regular KL polynomial
    if (pol.is_zero())
      continue;
    Split_integer eval(0);
    for (polynomials::Degree d=pol.size(); d-->0; )
      eval.times_s() += static_cast<int>(pol[d]); // evaluate at $q = s$
    // no test here, nonzero KL polynomials have nonzero evaluation at $q=1$

    if ((z_length-block.length(x))%2!=0) // when |l(z)-l(x)| odd
      eval.negate(); // flip sign (do alternating sum of KL column at |s|)
    for (const auto& pair : contrib[x])
      result.add_term(block.sr(pair.first,bm,gamma),eval*pair.second);
  }

  return result;
} // |Rep_table::KL_column_at_s|

bool Rep_table::has_KL_column(const StandardRepr& sr)
{
  assert(is_final(sr));

  BlockElt z; block_modifier bm;
  auto& block = lookup(sr,z,bm);
  return block.has_KL_column(z);
}

bool Rep_table::has_KL_Q_column(const StandardRepr& sr)
{
  assert(is_final(sr));

  BlockElt z; block_modifier bm;
  auto& block = lookup(sr,z,bm);
  return block.has_KL_Q_column(z);
}

SR_poly Rep_table::KL_column_at_s_to_height
  (const StandardRepr& p, level height_bound)
{
  assert(is_final(p));

  SR_poly result;
  if (p.height()>height_bound)
    return result;

  BlockElt start; block_modifier bm;
  auto& block = lookup_full_block(p,start,bm);

  const auto& gamma = p.gamma();
  assert(is_dominant_ratweight(root_datum(),gamma));

  // now fill remainder up to height; prepare for restriction to this subset
  BitMap retained(block.size());

  for (BlockElt z=0; z<block.size(); ++z)
  { StandardRepr q = sr(block.representative(z),bm,gamma);
    retained.set_to(z,q.height()<=height_bound);
  }

  kl::KL_table& KL_Q_tab // table of KL $Q$-polynomials; empty table first time
    = block.dual_KL_tab(&KL_poly_hash);
  for (BlockElt z=0; z<block.size(); ++z)
    if (retained.isMember(z))
      KL_Q_tab.unplug_hole(block.size()-1-z);
    else
      KL_Q_tab.plug_hole(block.size()-1-z); // not interested in this parameter

  KL_Q_tab.fill(); // fill whole table, except the plugged holes

  retained.clear(start+1,block.size()); // only the part from |p| on interests us

  const RankFlags singular = block.singular(bm,gamma); // singular simple coroots
  for (auto z: retained) // don't increment |it| here
    if (not block.survives(z,singular))
      retained.remove(z); // at the dual (Q) side we just ignore non-finals

  assert(retained.isMember(start)); // since |p| was final

  matrix::Vector<Split_integer> value_at_s; // polynomial evaluations at $q=s$
  value_at_s.reserve(KL_Q_tab.pol_store().size());
  for (auto& entry : KL_Q_tab.pol_store())
  { Split_integer val (0);
    for (unsigned d=entry.size(); d-->0;)
      val.times_s() += static_cast<int>(entry[d]); // Horner evaluate at s
    value_at_s.push_back(val);
  }


  // viewed from |block|, the |kl_tab| is lower triangular
  // build its transpose, restricted to |retained|, and evaluated at $q=-1$
  matrix::Matrix<Split_integer> Q_mat (retained.size()); // initialise identity
  { unsigned int i=0,j; unsigned int const top=block.size()-1;
    for (auto it=retained.begin(); it(); ++it,++i)
      for (auto jt=(j=i+1,std::next(it)); jt(); ++jt,++j)
	Q_mat(i,j) = value_at_s[KL_Q_tab.KL_pol_index(top-*jt,top-*it)];
  }

  auto signed_P = inverse_upper_triangular(Q_mat);
  // with signs in place, the alternating sum is obtained without any effort

  { const unsigned int j = retained.position(start); // final column
    auto it = retained.begin();
    for (unsigned int i=0; i<=j; ++i,++it)
      result.add_term(block.sr(*it,bm,gamma),signed_P(i,j));
  }

  return result;
} // |Rep_table::KL_column_at_s_to_height|

// maybe compute, and in any case return column of KL table for block element |z|
simple_list<std::pair<BlockElt,kl::KLPol> >
  Rep_table::KL_column(common_block& block, BlockElt y)
{
  const kl::KL_table& kl_tab =
    block.KL_tab(&KL_poly_hash,y+1); // fill silently up to |z|

  simple_list<std::pair<BlockElt,kl::KLPol> > result;
  for (BlockElt x=y+1; x-->0; )
  {
    const kl::KLPol& pol = kl_tab.KL_pol(x,y); // regular KL polynomial
    if (not pol.is_zero())
      result.emplace_front(x,pol);
  }

  return result;
} // |Rep_table::KL_column|

sl_list<std::pair<StandardRepr,int> >
  Rep_table::deformation_terms(StandardRepr&& sr)
{
  deform_readjust(sr); // necessary to ensure the following |assert| will hold
  assert(is_final(sr)); // in particular implies that |sr.gamma())| is dominant

  BlockElt cur; block_modifier bm; auto& block = lookup(sr,cur,bm);
  assert(cur<block.size());
  assert((involution_table().matrix(kgb().inv_nr(block.x(cur)))*bm.shift
	 +bm.shift).is_zero());
  const auto& gamma = sr.gamma();

  sl_list<std::pair<StandardRepr,int> > result;
  if (block.length(cur)==0)
    return result; // easy case, null result

  std::vector<BlockElt_pol> contrib = // precompute to-final mapping up to |cur|
    contributions(block,block.singular(bm,gamma),cur);
  sl_list<BlockElt> finals;
  for (BlockElt z=0; z<contrib.size(); ++z)
    if (not contrib[z].empty() and contrib[z].front().first==z)
      finals.push_front(z); // extract the final block elements in reverse order

  assert(not finals.empty() and finals.front()==cur);
  const kl::KL_table& kl_tab =
    block.KL_tab(&KL_poly_hash,cur+1); // fill silently up to |cur|

  std::unique_ptr<unsigned int[]> index // a sparse array, map final to position
    (new unsigned int [block.size()]); // unlike |std::vector| do not initialise

  unsigned pos=0;
  for (BlockElt z : finals)
    index[z]=pos++;

  // since we evaluate at $s=-1$ eventually, we can use integer coefficients
  std::vector<int> acc(finals.size(),0);
  std::vector<int> remainder(finals.size(),0); // coeff.s by |finals| position
  remainder.front()=1; // we initialised remainder = 1*sr_y
  auto cur_parity=block.length(cur)%2;

  pos=0;
  // basically |for(BlockElt z:finals)|, but |pos| needs increment on |continue|
  for (auto it=finals.begin(); not finals.at_end(it); ++it,++pos)
  {
    const int c_z = remainder[pos]; // coefficient of |-it| in |remainder|
    if (c_z==0)
      continue;
    const BlockElt z=*it; // element |pos| of |finals|; value decreases in loop
    const bool contribute = block.length(z)%2!=cur_parity;
    for (BlockElt x=z+1; x-->0; ) // for |x| from |z| down to |0| inclusive
    {
      const kl::KLPol& pol = kl_tab.KL_pol(x,z); // regular KL polynomial
      int eval = 0;
      for (polynomials::Degree d=pol.size(); d-->0; )
	eval = static_cast<int>(pol[d]) - eval; // evaluate at $q = -1$
      if (eval==0)
	continue; // polynomials with $-1$ as root do not contribute; skip
      if ((block.length(z)-block.length(x))%2!=0) // when |l(z)-l(x)| odd
	eval=-eval; // flip sign (do alternating sum of KL column at |-1|)
      for (auto jt=contrib[x].wcbegin(); not contrib[x].at_end(jt); ++jt)
      {
	auto j=index[jt->first]; // position where |P(x,z)| contributes
	assert(j>=pos); // triangularity of KLV polynomials
	int c =c_z*eval*jt->second;
	remainder[j] -= c;
	if (contribute) // optimisation will apply loop unswitching to this test
	  acc[j] += c; // here we contribute
      }
    }
    assert(remainder[pos]==0); // check relation of being inverse
  }

/*
   Transform coefficients of |acc| to polynomial |result|, taking into account
   the differences of |orientation_number| values between |z| and |cur|.

   The following could be done inside the previous loop at the end of its body,
   since |acc[pos]| has its definitive value after the iteration for |pos|.
   However we keep loops separate to maybe increase locality of the one above.
*/
  {
    const unsigned int orient_cur = orientation_number(block.sr(cur,bm,gamma));

    auto it = acc.begin(); // accumulator |acc| runs parallel to |finals| below
    for (const BlockElt z : finals)
    {
      const int c = *it++;
      if (c!=0) // test must follow |++it| !
      {
	const auto sr_z = block.sr(z,bm,gamma);
	auto coef = c*arithmetic::exp_i(orient_cur-orientation_number(sr_z));
	result.emplace_back(sr_z,coef);
      }
    }
    assert(it==acc.end());
  }

  return result;
} // |deformation_terms|

// recursively compute full deformation contributions on straight line to $\nu=0$
const deformation_unit& Rep_table::deformation(StandardRepr z)
{
  assert(is_final(z));
  if (z.gamma().denominator() > (1LL<<rank()))
    z = weyl::alcove_center(*this,z);

  auto h=alcove_hash.match(deformation_unit(*this,z,false));
  {
    deformation_unit& result = pool[h];
    if (result.has_def_contrib())
      return result;
  }

  interpreter::check_interrupt(); // make this recursive function interruptible

  KT_nr_pol P; // accumulator for $K$-types produced by deformation
  RatNumList rp=reducibility_points(z);
  // working towards $\nu=0$ might improve chances for reusage of early results:
  for (unsigned i=rp.size(); i-->0; )
    for (auto& term : deformation_terms(scale(z,rp[i])))
    {
      const deformation_unit& def =
	deformation(std::move(term.first)); // recursion
      P.add_multiple(def.LKTs(),term.second);
      P.add_multiple(def.deformation_contribution(),2*term.second);
    }

  pool[h].set_def_contrib(std::move(P));
  return pool[h];
} // |Rep_table::deformation|

bool Rep_table::has_deformation(const StandardRepr& z)
{
  assert(is_final(z));

  auto h=alcove_hash.find(deformation_unit(*this,z,false));
  return h!=alcove_hash.empty and pool[h].has_def_contrib();
}

K_type_nr_poly Rep_table::full_deformation(const StandardRepr& z)
// that |z| is dominant and final is a precondition assured in the recursion
// for more general |z|, do the preconditioning outside the recursion
{
  assert(is_final(z));

  K_type_nr_poly result;
  auto& du = deformation(z);
  result = K_type_nr_poly::convert(du.LKTs());
  result.add_multiple(du.deformation_contribution(),Split_integer(1,-1));
  return result;
} // |Rep_table::full_deformation|


// basic computation of twisted KL column sum, no tabulation of the result
SR_poly twisted_KL_sum
( ext_block::ext_block& eblock, BlockElt y, const blocks::common_block& parent,
  const RatWeight& gamma) // infinitesimal character, possibly singular
{
  // compute cumulated KL polynomials $P_{x,y}$ with $x\leq y$ survivors

  // start with computing twisted KL polynomials for the entire block
  std::vector<ext_kl::Pol> pool;
  ext_KL_hash_Table hash(pool,4);
  ext_kl::KL_table twisted_KLV(eblock,&hash);
  twisted_KLV.fill_columns(y+1); // fill table up to |y| inclusive

  // make a copy of |pool| in which polynomials have been evaluated as |s|
  std::vector<Split_integer> pool_at_s; pool_at_s.reserve(pool.size());
  for (unsigned i=0; i<pool.size(); ++i)
    if (pool[i].is_zero())
      pool_at_s.push_back(Split_integer(0,0));
    else
    { const auto& P = pool[i];
      auto d=P.degree();
      Split_integer eval(P[d]);
      while (d-->0)
	eval.times_s()+=static_cast<int>(P[d]);
      pool_at_s.push_back(eval);
    }

  RankFlags singular_orbits; // flag singulars among orbits
  { const RankFlags simple_is_singular = parent.singular(gamma);
    for (weyl::Generator s=0; s<eblock.rank(); ++s)
      singular_orbits.set(s,simple_is_singular[eblock.orbit(s).s0]);
  }

  auto contrib = contributions(eblock,singular_orbits,y);

  SR_poly result;
  const unsigned int parity = eblock.length(y)%2;
  for (BlockElt x=0; x<=y; ++x)
  { const auto& p = twisted_KLV.KL_pol_index(x,y);
    Split_integer eval = p.second ? -pool_at_s[p.first] : pool_at_s[p.first];
    if (eblock.length(x)%2!=parity) // flip sign at odd length difference
      eval = -eval;
    for (const auto& pair : contrib[x])
      result.add_term(parent.sr(eblock.z(pair.first),gamma), eval*pair.second);
  }

  return result;
} // |twisted_KL_sum|

// Compute and return sum of KL polynomials at $s$ for final parameter |z|
// (since |delta| need not be the inner class involution, no storage is done).
SR_poly twisted_KL_column_at_s
  (const Rep_context& rc, StandardRepr z, const WeightInvolution& delta)
  // |z| must be delta-fixed, nonzero and final
{
  assert(rc.is_final(z));
  auto zm = StandardReprMod::mod_reduce(rc,z);
  common_context ctxt(rc,z.gamma());
  blocks::common_block block(ctxt,zm); // build full block
  auto eblock = block.extended_block(delta);
  return twisted_KL_sum(eblock,eblock.element(block.lookup(zm)),block,z.gamma());
} // |twisted_KL_column_at_s|

// Look up or compute and return the alternating sum of twisted KL polynomials
// at the inner class involution for final parameter |z|, evaluated at $q=s$
SR_poly Rep_table::twisted_KL_column_at_s(const StandardRepr& sr)
  // |z| must be inner-class-twist-fixed, nonzero and final
{
  assert(is_final(sr) and sr==inner_twisted(sr));
  BlockElt y0; block_modifier bm;
  auto& block = lookup(sr,y0,bm);
  auto& eblock = block.extended_block(bm,&poly_hash);
/* At this point integral roots for |block| through |bm| are in |bm.simp_int|,
   ordered; the |eblock.folded_generators()| are orbits in |bm.simp_int|
*/
  RankFlags singular_orbits; // flag singulars among orbits for |eblock|
  { // the components |s0|, |s1| in said orbits index transformed simply int set
    RankFlags simple_is_singular; // so using |block.singular| is wrong here
    const RootDatum& rd = root_datum();
    const auto& num = sr.gamma().numerator();
    unsigned int s=0; // runs over simply integral indices of transformed |block|
    for (RootNbr alpha : bm.simp_int) // these are in increasing order
      simple_is_singular.set(s++,rd.coroot(alpha).dot(num)==0);
    singular_orbits = // fold singularity information to |eblock| generators
      ext_block::reduce_to(eblock.folded_generators(),simple_is_singular);
  }

  const BlockElt y = eblock.element(y0);
  auto contrib = contributions(eblock,singular_orbits,y);

  sl_list<BlockElt> finals; // these have numbering for |eblock|!
  for (BlockElt z=0; z<=y; ++z)
    if (not contrib[z].empty() and contrib[z].front().first==z)
      finals.push_front(z); // accumulate in reverse order

  const auto& kl_tab = eblock.kl_table(&poly_hash,y+1);

  SR_poly result;
  const auto& gamma=sr.gamma();
  const RatWeight gamma_rho = gamma-rho(block.root_datum());
  auto y_length=block.length(y0);

  for (BlockElt x=y+1; x-->0; )
  {
    const auto& pol = kl_tab.P(x,y); // twisted KL polynomial
    if (pol.is_zero())
      continue;
    Split_integer eval(0);
    for (polynomials::Degree d=pol.size(); d-->0; )
      eval.times_s() += pol[d]; // evaluate at $q = s$

    if ((y_length-block.length(eblock.z(x)))%2!=0) // when |l(y)-l(x)| odd
      eval.negate(); // flip sign (do alternating sum of KL column at |s|)
    for (const auto& pair : contrib[x])
      result.add_term(block.sr(eblock.z(pair.first),bm,gamma),eval*pair.second);
  }

  return result;
} // |Rep_table::twisted_KL_column_at_s|

sl_list<std::pair<StandardRepr,int> >
  Rep_table::twisted_deformation_terms(const StandardRepr& sr)
{ // contrary to |deformation_terms|, adjusting to final is caller's duty
  assert(is_final(sr));
  BlockElt cur; block_modifier bm; auto& block = lookup(sr,cur,bm);

#ifndef NDEBUG
  {
    auto rep = block.representative(cur);
    shift(bm.shift,rep);
    transform<false>(bm.w,rep);
    assert(rep==StandardReprMod::mod_reduce(*this,sr));
  }
#endif
  auto& eblock = block.extended_block(bm,&poly_hash);

  assert(eblock.is_present(cur));
  const BlockElt y = eblock.element(cur);
  const auto& gamma = sr.gamma();

  sl_list<std::pair<StandardRepr,int> > result;
  if (block.length(cur)==0)
    return result; // easy case, null result

  RankFlags singular_orbits; // flag singulars among orbits
  { // those orbits' components |s0|, |s1| index transformed simply int set
    RankFlags simple_is_singular; // so using |block.singular| is wrong here
    const RootDatum& rd = root_datum();
    const auto& num = gamma.numerator();
    unsigned int s=0; // runs over transformed |block| simply integral indices
    for (RootNbr alpha : bm.simp_int) // these are in increasing order
      simple_is_singular.set(s++,rd.coroot(alpha).dot(num)==0);
    singular_orbits = // fold singularity information to |eblock| generators
      ext_block::reduce_to(eblock.folded_generators(),simple_is_singular);
  }


  auto contrib = repr::contributions(eblock,singular_orbits,y);
  sl_list<BlockElt> finals; // these have numbering for |eblock|!
  for (BlockElt z=0; z<contrib.size(); ++z)
    if (not contrib[z].empty() and contrib[z].front().first==z)
      finals.push_front(z); // accumulate in reverse order

  const auto& kl_tab = eblock.kl_table(&poly_hash,y+1);


  std::unique_ptr<unsigned int[]> index // a sparse array, map final to position
    (new unsigned int [eblock.size()]); // unlike |std::vector| do not initialise

  unsigned pos=0;
  for (auto z : finals)
    index[z]=pos++;

  // since we evaluate at $s=-1$ eventually, we can use integer coefficients
  std::vector<int> acc(finals.size(),0);
  std::vector<int> remainder(finals.size(),0); // coeff.s by |survivor| position
  remainder.front()=1; // we initialised remainder = 1*sr_y
  auto cur_parity=block.length(cur)%2;

  pos=0;
  // basically |for(BlockElt z:finals)|, but |pos| needs increment on |continue|
  for (auto it=finals.begin(); not finals.at_end(it); ++it,++pos)
  {
    const int c_z = remainder[pos]; // coefficient of |*it| in |remainder|
    if (c_z==0)
      continue;
    const BlockElt z=*it; // element |pos| of |finals|; value decreases in loop
    const bool contribute = block.length(eblock.z(z))%2!=cur_parity;
    for (auto x : kl_tab.nonzero_column(z))
    { int val = 0;
      ext_kl::Pol P = kl_tab.P(x,z);
      if (P.is_zero())
	continue; // polynomials with $-1$ as root do not contribute; skip
      for (unsigned d=P.size(); d-->0;) // Horner evaluate |entry| at -1
	val = P[d]-val;
      if ((block.length(eblock.z(x))-block.length(eblock.z(z)))%2!=0)
	val = -val;
      for (auto jt=contrib[x].wcbegin(); not contrib[x].at_end(jt); ++jt)
      {
	auto j=index[jt->first]; // position where |P(x,z)| contributes
	assert(j>=pos); // triangularity of KLV polynomials
	int c =c_z*val*jt->second;
	remainder[j] -= c;
	if (contribute) // optimisation will apply loop unswitching to this test
	  acc[j] += c; // here we contribute
      }
    }
    assert(remainder[pos]==0); // check relation of being inverse
  }
  {
    const unsigned int orient_cur = orientation_number(block.sr(cur,bm,gamma));

    auto it = acc.begin(); // accumulator |acc| runs parallel to |finals| below
    for (const BlockElt f : finals)
    {
      const int c = *it++;
      if (c!=0)
      {
	const auto sr_zf =
	  block.sr(eblock.z(f),bm,gamma); // renumber |f| to |block|
	auto coef = c*arithmetic::exp_i(orient_cur-orientation_number(sr_zf));
	result.emplace_back(sr_zf,coef);
      }
    }
    assert(it==acc.end());
  }

  return result;
} // |twisted_deformation_terms|


const deformation_unit&
  Rep_table::twisted_deformation(StandardRepr z, bool& flip)
{
  assert(is_final(z));
  assert(is_delta_fixed(z));
  if (z.gamma().denominator() > (1LL<<rank()))
    z = weyl::alcove_center(*this,z);

  const auto& delta = inner_class().distinguished();

  auto h = alcove_hash.match(deformation_unit(*this,z,true));
  if (not pool[h].is_delta_fixed()) // previous value was from untwisted case
    pool[h].replace_sample(z); // replace by our value, was tested delta-fixed
  if (pool[h].has_twdef_contrib())
  {
    Ext_rep_context ctxt(*this,delta);
    auto E =
      ext_block::shifted_default_extension(ctxt,z,pool[h].sample.gamma());
    flip ^= not ext_block::is_default(E); // switch |flip| if not default
    return pool[h];
  }

  KT_nr_pol P { std::less<K_type_nr>() }; // order terms using |K_type_hash|
  { // compute the LKTs with possible sign flips, using |extended_scale_to_0|
    auto z_K = ext_block::extended_scale_to_0(*this,z,delta);
    for (auto&& term : z_K) // look up K-types, map coefs to |int|, and reorder
      P.add_term(K_type_hash.match(std::move(term.first)),
		 term.second.s_to_minus_1());
    pool[h].set_LKTs_at_minus_1(std::move(P));
  }

  interpreter::check_interrupt(); // make this recursive function interruptible
  P.clear(); // ensure we restart correctly at 0
  RatNumList rp=reducibility_points(z);

  // compute the deformation terms at all reducibility points
  for (unsigned i=rp.size(); i-->0; )
  {
    std::pair<StandardRepr,bool> p =
      ext_block::scaled_extended_finalise(*this,z,delta,rp[i]);
    for (auto&& term : twisted_deformation_terms(p.first))
    {
      bool flip_def=p.second; // initialise to flip from scaling |z| by |rp[i]|
      const auto& def =
	twisted_deformation(std::move(term.first),flip_def); // recursion
      if (flip_def) // test result of |p.second| altered by |twisted_deformation|
	term.second = -term.second; // negate if a flip comes out
      P.add_multiple(def.LKTs_at_minus_1(),term.second);
      P.add_multiple(def.twisted_deformation_contribution(),2*term.second);
    }
  } // |for(i)|

  pool[h].set_twisted_contribution(std::move(P));
  return pool[h];

} // |Rep_table::twisted_deformation (StandardRepr z)|


bool Rep_table::has_twisted_deformation(const StandardRepr& z)
{
  assert(is_final(z));
  assert(is_delta_fixed(z));

  auto h=alcove_hash.find(deformation_unit(*this,z,false));
  return h!=alcove_hash.empty and pool[h].has_twdef_contrib();
}

K_type_nr_poly Rep_table::twisted_full_deformation(const StandardRepr& z)
{
  assert(is_final(z));
  assert(is_delta_fixed(z));

  K_type_nr_poly result { std::less<K_type_nr>() };
  bool flipper=false;
  auto& du = twisted_deformation(z,flipper);
  result.add_multiple(du.LKTs(),Split_integer(1,1));
  result.add_multiple(du.LKTs_at_minus_1(),
		      flipper ? Split_integer(-1,1) : Split_integer(1,-1));
  {
    auto halve = [](Split_integer c) -> Split_integer
      { assert(c.e()%2==0 and c.s()%2==0);
	return Split_integer(c.e()/2,c.s()/2);
      };
    result.map_coefficents(halve);
  }

  result.add_multiple(du.twisted_deformation_contribution(),
		      Split_integer(1,-1));
  return result;
} // |Rep_table::twisted_full_deformation (StandardRepr z)|

K_type_poly export_K_type_pol(const Rep_table& rt,const K_type_nr_poly& P)
{
  K_type_poly::poly result; // an instance of |std::vector|
  result.reserve(P.size());
  for (const auto& term : P)
    result.emplace_back(rt.stored_K_type(term.first),term.second);
  return { std::move(result), true }; // sort, convert to |K_type_poly|
}

//			|common_context| methods

common_context::common_context (const Rep_context& rc, const RatWeight& gamma)
: rep_con(rc)
, simply_int(rootdata::integrality_simples(rc.root_datum(),gamma))
, sub(rc.root_datum(),simply_int)
{} // |common_context::common_context|

// constructor for block defined by |loc| that was set by |Reduced_param::reduce|
common_context::common_context
  (const Rep_context& rc, const locator& loc)
: rep_con(rc)
, simply_int(rc.inner_class().int_item(loc.int_syst_nr).image_simples(loc.w))
, sub(rc.root_datum(),simply_int) // construct and store image subsystem
{} // |common_context::common_context|

// get status of integrally-simple |s| for |x|, and whether some type 1 or C-
std::pair<gradings::Status::Value,bool>
  common_context::status(weyl::Generator s, KGBElt x) const
{
  const auto& conj = sub.to_simple(s); // conjugator to simple in full system
  KGBElt conj_x = kgb().cross(conj,x);
  const auto t=sub.simple(s); // the simple root that |s| conjugates to
  const auto stat = kgb().status(t,conj_x);
  return std::make_pair(stat,
			stat==gradings::Status::Real
			? kgb().isDoubleCayleyImage(t,conj_x) // real type 1
			: stat==gradings::Status::Complex
			? kgb().isDescent(t,conj_x)
			: conj_x!=kgb().cross(t,conj_x)); // nc imaginary type 1
}

StandardReprMod common_context::cross
    (weyl::Generator s, const StandardReprMod& z) const
{
  const auto& full_datum = full_root_datum();
  const auto& refl = sub.reflection(s); // reflection word in full system
  const KGBElt new_x = kgb().cross(refl,z.x());
  RatWeight gamma_lambda = z.gamma_lambda(); // take modifiable copy

  const auto& i_tab = involution_table();
  RootNbrSet pos_neg = pos_to_neg(full_datum,refl);
  pos_neg &= i_tab.real_roots(kgb().inv_nr(z.x())); // only real roots for |z|
  gamma_lambda -= root_sum(full_datum,pos_neg); // correction for $\rho_r$'s
  subsys().simple_reflect(s,gamma_lambda.numerator()); // integrally simple
  return StandardReprMod::build(rc(),new_x,gamma_lambda);
}

// whether integrally simple root |s|, supposed real, is parity for |z|
bool common_context::is_parity
    (weyl::Generator s, const StandardReprMod& z) const
{
  const auto& full_datum = full_root_datum();
  const auto& i_tab = involution_table();
  const auto& real_roots = i_tab.real_roots(kgb().inv_nr(z.x()));
  assert(real_roots.isMember(sub.parent_nr_simple(s)));
  const Coweight& alpha_hat = subsys().simple_coroot(s);
  const int eval = z.gamma_lambda().dot(alpha_hat);
  const int rho_r_corr = alpha_hat.dot(full_datum.twoRho(real_roots))/2;
  return (eval+rho_r_corr)%2!=0;
}

StandardReprMod common_context::down_Cayley
    (weyl::Generator s, const StandardReprMod& z) const
{
  assert(is_parity(s,z)); // which also asserts that |z| is real for |s|
  const auto& full_datum = full_root_datum();
  const auto& conj = sub.to_simple(s); // word in full system
  const KGBElt conj_x = kgb().cross(conj,z.x());
  const KGBElt new_x =
    kgb().cross(kgb().inverseCayley(sub.simple(s),conj_x).first,conj);
  RatWeight gamma_lambda = z.gamma_lambda(); // will be shifted below

  const auto& i_tab = involution_table();
  RootNbrSet pos_neg = pos_to_neg(full_datum,conj);
  RootNbrSet real_flip = i_tab.real_roots(kgb().inv_nr(z.x()));
  real_flip ^= i_tab.real_roots(kgb().inv_nr(new_x));
  pos_neg &= real_flip; // posroots that change real status and map to negative
  gamma_lambda += root_sum(full_datum,pos_neg); // correction of $\rho_r$'s
  return StandardReprMod::build(rc(),new_x,gamma_lambda);
}

StandardReprMod common_context::up_Cayley
    (weyl::Generator s, const StandardReprMod& z) const
{
  const auto& full_datum = full_root_datum();
  const auto& conj = sub.to_simple(s); // word in full system
  const KGBElt conj_x = kgb().cross(conj,z.x());
  assert(kgb().status(sub.simple(s),conj_x)==
	 gradings::Status::ImaginaryNoncompact);
  const auto new_x = kgb().cross(kgb().cayley(sub.simple(s),conj_x),conj);
  RatWeight gamma_lambda = z.gamma_lambda(); // will be shifted below

  const auto& i_tab = involution_table();
  const RootNbrSet& upstairs_real_roots = i_tab.real_roots(kgb().inv_nr(new_x));
  RootNbrSet real_flip = upstairs_real_roots;
  real_flip ^= i_tab.real_roots(kgb().inv_nr(z.x())); // remove downstairs reals

  RootNbrSet pos_neg = pos_to_neg(full_datum,conj);
  pos_neg &= real_flip; // posroots that change real status and map to negative
  gamma_lambda += root_sum(full_datum,pos_neg); // correction of $\rho_r$'s

  // correct in case the parity condition fails for our raised |gamma_lambda|
  const Coweight& alpha_hat = subsys().simple_coroot(s);
  const int rho_r_corr = // integer since alpha is among |upstairs_real_roots|
    alpha_hat.dot(full_datum.twoRho(upstairs_real_roots))/2;
  const int eval = gamma_lambda.dot(alpha_hat);
  if ((eval+rho_r_corr)%2==0) // parity condition says it should be 1
    gamma_lambda += RatWeight(subsys().simple_root(s),2); // add half-alpha

  return StandardReprMod::build(rc(),new_x,gamma_lambda);
}


Weight Rep_context::to_simple_shift
  (InvolutionNbr theta, InvolutionNbr theta_p, RootNbrSet S) const
{ const InvolutionTable& i_tab = involution_table();
  S &= (i_tab.real_roots(theta) ^i_tab.real_roots(theta_p));
  return root_sum(root_datum(),S);
}


//			|Ext_rep_context| methods

Ext_rep_context::Ext_rep_context
  (const Rep_context& rc, const WeightInvolution& delta)
    : rep_con(rc)
    , d_delta(delta)
    , pi_delta(rc.root_datum().rootPermutation(delta))
    , delta_fixed_roots(fixed_points(pi_delta))
    , twist()
{
  const RootDatum& rd = rc.root_datum();
  for (weyl::Generator s=0; s<rd.semisimple_rank(); ++s)
    twist[s] = rd.simpleRootIndex(delta_of(rd.simpleRootNbr(s)));

} // |Ext_rep_context::Ext_rep_context|

Ext_rep_context::Ext_rep_context (const repr::Rep_context& rc)
  : Ext_rep_context(rc, rc.inner_class().distinguished()) {}


bool Ext_rep_context::is_very_complex
  (InvolutionNbr theta, RootNbr alpha) const
{ const auto& i_tab = rep_con.involution_table();
  const auto& rd = root_datum();
  assert (rd.is_posroot(alpha)); // this is a precondition
  auto image = i_tab.root_involution(theta,alpha);
  make_positive(rd,image);
  return image!=alpha and image!=delta_of(alpha);
}

/*
  For the conjugation to simple scenario, we compute a set of positive roots
  that become negative under an element of $W^\delta$ that makes the
  integrally-simple root(s) in question simple. From this set |S|, and the
  involutions at both ends of the link in the block, the function |shift_flip|
  computes whether an additional flip is to be added to the link.

  This comes from an action of |delta| on a certain top wedge product of
  root spaces, and the formula below tells whether that action is by $-1$.
*/
bool Ext_rep_context::shift_flip
  (InvolutionNbr theta, InvolutionNbr theta_p, RootNbrSet S) const
{ S.andnot(delta_fixed()); // $\delta$-fixed roots won't contribute

  unsigned count=0; // will count 2-element |delta|-orbit elements
  for (auto it=S.begin(); it(); ++it)
    if (is_very_complex(theta,*it) != is_very_complex(theta_p,*it) and
	not root_datum().sum_is_root(*it,delta_of(*it)))
      ++count;

  assert(count%2==0); // since |pos_to_neg| is supposed to be $\delta$-stable
  return count%4!=0;
}

  } // |namespace repr|
} // |namespace atlas|
