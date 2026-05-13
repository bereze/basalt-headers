/**
BSD 3-Clause License

This file is part of the Basalt project.
https://gitlab.com/VladyslavUsenko/basalt-headers.git

Copyright (c) 2021-2022, Collabora Ltd.
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

* Redistributions of source code must retain the above copyright notice, this
  list of conditions and the following disclaimer.

* Redistributions in binary form must reproduce the above copyright notice,
  this list of conditions and the following disclaimer in the documentation
  and/or other materials provided with the distribution.

* Neither the name of the copyright holder nor the names of its
  contributors may be used to endorse or promote products derived from
  this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

@file
@brief Implementation of pinhole camera model with radial-tangential distortion
       using OpenCV radial-tangential model (k1, k2, p1, p2)
@author Generated from pinhole_radtan8_camera.hpp
*/

#pragma once

#include <basalt/camera/camera_static_assert.hpp>

#include <basalt/utils/sophus_utils.hpp>

// clang-format off
// Scalar might not be a literal type (e.g., when Scalar = ceres::Jet), so we
// cannot use constexpr. These are undefined at the end of the file.
#define SN1 Scalar{-1}
#define S0 Scalar{0}
#define S1 Scalar{1}
#define S2 Scalar{2}
#define S3 Scalar{3}
// clang-format on

namespace basalt {

using std::abs;
using std::max;
using std::sqrt;

/// @brief Pinhole camera model with OpenCV radial-tangential distortion
///
/// This model has N=8 parameters with \f$\mathbf{i} = [
/// f_x, f_y, c_x, c_y, k_1, k_2, p_1, p_2 ]^T \f$ and an optional
/// $r'_{max}$ to limit the valid projection domain.
template <typename Scalar_ = double>
class PinholeRadtan4Camera {
 public:
  using Scalar = Scalar_;
  static constexpr int N = 8;  ///< Number of intrinsic parameters.

  using Vec2 = Eigen::Matrix<Scalar, 2, 1>;
  using Vec3 = Eigen::Matrix<Scalar, 3, 1>;
  using Vec4 = Eigen::Matrix<Scalar, 4, 1>;

  using VecN = Eigen::Matrix<Scalar, N, 1>;

  using Mat22 = Eigen::Matrix<Scalar, 2, 2>;
  using Mat24 = Eigen::Matrix<Scalar, 2, 4>;
  using Mat2N = Eigen::Matrix<Scalar, 2, N>;

  using Mat42 = Eigen::Matrix<Scalar, 4, 2>;
  using Mat4N = Eigen::Matrix<Scalar, 4, N>;

  /// @brief Default constructor with zero intrinsics
  PinholeRadtan4Camera() {
    param_.setZero();
    rpmax_ = S0;
  }

  /// @brief Construct camera model with given vector of intrinsics
  ///
  /// @param[in] p vector of intrinsic parameters [fx, fy, cx, cy, k1, k2, p1,
  /// p2]
  /// @param[in] rpmax Optional. Radius of a circle that approximates the valid
  /// projection domain area.
  /// If -1, one will be estimated with @ref computeRpmax().
  explicit PinholeRadtan4Camera(const VecN& p, Scalar rpmax = SN1) {
    param_ = p;
    rpmax_ = rpmax == SN1 ? computeRpmax() : rpmax;
  }

  /// @brief Cast to different scalar type
  template <class Scalar2>
  PinholeRadtan4Camera<Scalar2> cast() const {
    return PinholeRadtan4Camera<Scalar2>(param_.template cast<Scalar2>());
  }

  /// @brief Camera model name
  static std::string getName() { return "pinhole-radtan4"; }

  /// @brief Computes an estimate for the \f$ r'_{max} \f$ value for this camera
  /// if not provided.
  Scalar computeRpmax() {
    Scalar rpmax_backup = rpmax_;
    rpmax_ = S0;

    const int MAX_ITERS{1000};
    const Scalar STEP_SIZE{0.1};
    const Scalar MIN_REL_STEP{0.0001};
    const Scalar NUDGE{0.1};
    const Scalar CORNER_BOUND_SCALE{1.5};
    const Scalar RPMAX_SCALE{0.85};

    const Scalar& fx = param_[0];
    const Scalar& fy = param_[1];
    const Scalar& cx = param_[2];
    const Scalar& cy = param_[3];

    Vec2 almost_central_pixel{NUDGE * fx + cx, NUDGE * fy + cy};
    Vec3 acp_uproj;
    bool unproject_success = unproject(almost_central_pixel, acp_uproj);
    BASALT_ASSERT(unproject_success);
    acp_uproj /= acp_uproj.z();
    Vec2 guess{acp_uproj.x(), acp_uproj.y()};

    auto rpp2 = [this](Vec2 xy) {
      Vec2 xypp;
      distort(xy, xypp);
      return xypp.squaredNorm();
    };

    auto numeric_rpp2_jacobian = [&rpp2](Vec2 xy) {
      const Scalar eps = Sophus::Constants<Scalar>::epsilonSqrt();
      const auto sign = [](Scalar n) { return n < S0 ? SN1 : S1; };
      const Scalar hx = eps * sign(xy.x()) * max(S1, xy.x());
      const Scalar hy = eps * sign(xy.y()) * max(S1, xy.y());

      const auto& f = rpp2;
      const Scalar f_xy = f(xy);
      const Scalar df_dx = (f(xy + Vec2{hx, S0}) - f_xy) / hx;
      const Scalar df_dy = (f(xy + Vec2{S0, hy}) - f_xy) / hy;
      return Vec2{df_dx, df_dy};
    };

    auto rp2 = [this](Vec2 uv) {
      Vec3 xyz;
      unproject(uv, xyz);
      xyz /= xyz.z();
      return xyz.x() * xyz.x() + xyz.y() * xyz.y();
    };

    const Scalar w = S2 * cx;
    const Scalar h = S2 * cy;
    const std::vector<Vec2> corners = {{S0, S0}, {w, S0}, {S0, h}, {w, h}};
    Scalar corners_maxrp2{-1};
    for (const Vec2& uv : corners) {
      const Scalar corner_rp2 = rp2(uv);
      if (corner_rp2 > corners_maxrp2) {
        corners_maxrp2 = corner_rp2;
      }
    }
    const Scalar domain_bound = corners_maxrp2 * CORNER_BOUND_SCALE;

    Vec2 x = guess;
    Scalar rpp2_x = rpp2(x);
    bool diverged = false;
    for (int i = 1; i < MAX_ITERS; i++) {
      x += STEP_SIZE * numeric_rpp2_jacobian(x);

      const Scalar rp2_x = x.squaredNorm();
      if (rp2_x > domain_bound) {
        diverged = true;
        break;
      }

      const Scalar old_rpp2_x = rpp2_x;
      rpp2_x = rpp2(x);
      if (abs(rpp2_x - old_rpp2_x) < MIN_REL_STEP * old_rpp2_x) {
        break;
      }
    }

    const Scalar rpmax = diverged ? S0 : RPMAX_SCALE * x.norm();

    rpmax_ = rpmax_backup;
    return rpmax;
  }

  template <class DerivedPoint3D, class DerivedPoint2D,
            class DerivedJ3D = std::nullptr_t,
            class DerivedJparam = std::nullptr_t>
  inline bool project(const Eigen::MatrixBase<DerivedPoint3D>& p3d,
                      Eigen::MatrixBase<DerivedPoint2D>& proj,
                      DerivedJ3D d_proj_d_p3d = nullptr,
                      DerivedJparam d_proj_d_param = nullptr) const {
    checkProjectionDerivedTypes<DerivedPoint3D, DerivedPoint2D, DerivedJ3D,
                                DerivedJparam, N>();

    const typename EvalOrReference<DerivedPoint3D>::Type p3d_eval(p3d);

    const Scalar& fx = param_[0];
    const Scalar& fy = param_[1];
    const Scalar& cx = param_[2];
    const Scalar& cy = param_[3];
    const Scalar& k1 = param_[4];
    const Scalar& k2 = param_[5];
    const Scalar& p1 = param_[6];
    const Scalar& p2 = param_[7];

    const Scalar& x = p3d_eval[0];
    const Scalar& y = p3d_eval[1];
    const Scalar& z = p3d_eval[2];

    const Scalar xp = x / z;
    const Scalar yp = y / z;
    const Scalar rp2 = xp * xp + yp * yp;
    const Scalar cdist = S1 + rp2 * (k1 + rp2 * k2);
    const Scalar deltaX = S2 * p1 * xp * yp + p2 * (rp2 + S2 * xp * xp);
    const Scalar deltaY = S2 * p2 * xp * yp + p1 * (rp2 + S2 * yp * yp);
    const Scalar xpp = xp * cdist + deltaX;
    const Scalar ypp = yp * cdist + deltaY;
    const Scalar u = fx * xpp + cx;
    const Scalar v = fy * ypp + cy;

    proj[0] = u;
    proj[1] = v;

    bool positive_z = z >= Sophus::Constants<Scalar>::epsilonSqrt();
    bool in_injective_area = rpmax_ == S0 ? true : rp2 <= rpmax_ * rpmax_;
    bool is_valid = positive_z && in_injective_area;

    if constexpr (!std::is_same_v<DerivedJ3D, std::nullptr_t>) {
      BASALT_ASSERT(d_proj_d_p3d);

      d_proj_d_p3d->setZero();

      const Scalar inv_z = S1 / z;
      const Scalar dxp_dx = inv_z;
      const Scalar dxp_dy = S0;
      const Scalar dxp_dz = -xp * inv_z;
      const Scalar dyp_dx = S0;
      const Scalar dyp_dy = inv_z;
      const Scalar dyp_dz = -yp * inv_z;

      const Scalar dcdist_d_r2 = k1 + S2 * k2 * rp2;
      const Scalar dcdist_d_xp = dcdist_d_r2 * S2 * xp;
      const Scalar dcdist_d_yp = dcdist_d_r2 * S2 * yp;

      const Scalar ddeltaX_d_xp = S2 * p1 * yp + S2 * S3 * p2 * xp;
      const Scalar ddeltaX_d_yp = S2 * p1 * xp + S2 * p2 * yp;
      const Scalar ddeltaY_d_xp = S2 * p2 * yp + S2 * p1 * xp;
      const Scalar ddeltaY_d_yp = S2 * p2 * xp + S2 * S3 * p1 * yp;

      const Scalar dxpp_d_xp = cdist + xp * dcdist_d_xp + ddeltaX_d_xp;
      const Scalar dxpp_d_yp = xp * dcdist_d_yp + ddeltaX_d_yp;
      const Scalar dypp_d_xp = yp * dcdist_d_xp + ddeltaY_d_xp;
      const Scalar dypp_d_yp = cdist + yp * dcdist_d_yp + ddeltaY_d_yp;

      const Scalar du_dx = fx * (dxpp_d_xp * dxp_dx + dxpp_d_yp * dyp_dx);
      const Scalar du_dy = fx * (dxpp_d_xp * dxp_dy + dxpp_d_yp * dyp_dy);
      const Scalar du_dz = fx * (dxpp_d_xp * dxp_dz + dxpp_d_yp * dyp_dz);
      const Scalar dv_dx = fy * (dypp_d_xp * dxp_dx + dypp_d_yp * dyp_dx);
      const Scalar dv_dy = fy * (dypp_d_xp * dxp_dy + dypp_d_yp * dyp_dy);
      const Scalar dv_dz = fy * (dypp_d_xp * dxp_dz + dypp_d_yp * dyp_dz);

      (*d_proj_d_p3d)(0, 0) = du_dx;
      (*d_proj_d_p3d)(0, 1) = du_dy;
      (*d_proj_d_p3d)(0, 2) = du_dz;
      (*d_proj_d_p3d)(1, 0) = dv_dx;
      (*d_proj_d_p3d)(1, 1) = dv_dy;
      (*d_proj_d_p3d)(1, 2) = dv_dz;
    } else {
      UNUSED(d_proj_d_p3d);
    }

    if constexpr (!std::is_same_v<DerivedJparam, std::nullptr_t>) {
      BASALT_ASSERT(d_proj_d_param);
      d_proj_d_param->setZero();

      const Scalar r2 = rp2;
      const Scalar r4 = r2 * r2;
      const Scalar xpp_param =
          xp * cdist + S2 * p1 * xp * yp + p2 * (r2 + S2 * xp * xp);
      const Scalar ypp_param =
          yp * cdist + S2 * p2 * xp * yp + p1 * (r2 + S2 * yp * yp);

      (*d_proj_d_param)(0, 0) = xpp_param;
      (*d_proj_d_param)(0, 1) = S0;
      (*d_proj_d_param)(0, 2) = S1;
      (*d_proj_d_param)(0, 3) = S0;
      (*d_proj_d_param)(0, 4) = fx * xp * r2;
      (*d_proj_d_param)(0, 5) = fx * xp * r4;
      (*d_proj_d_param)(0, 6) = fx * S2 * xp * yp;
      (*d_proj_d_param)(0, 7) = fx * (r2 + S2 * xp * xp);

      (*d_proj_d_param)(1, 0) = S0;
      (*d_proj_d_param)(1, 1) = ypp_param;
      (*d_proj_d_param)(1, 2) = S0;
      (*d_proj_d_param)(1, 3) = S1;
      (*d_proj_d_param)(1, 4) = fy * yp * r2;
      (*d_proj_d_param)(1, 5) = fy * yp * r4;
      (*d_proj_d_param)(1, 6) = fy * (r2 + S2 * yp * yp);
      (*d_proj_d_param)(1, 7) = fy * S2 * xp * yp;
    } else {
      UNUSED(d_proj_d_param);
    }

    return is_valid;
  }

  template <class DerivedJundist = std::nullptr_t>
  inline void distort(const Vec2& undist, Vec2& dist,
                      DerivedJundist d_dist_d_undist = nullptr) const {
    const Scalar& k1 = param_[4];
    const Scalar& k2 = param_[5];
    const Scalar& p1 = param_[6];
    const Scalar& p2 = param_[7];

    const Scalar xp = undist.x();
    const Scalar yp = undist.y();
    const Scalar rp2 = xp * xp + yp * yp;
    const Scalar cdist = S1 + rp2 * (k1 + rp2 * k2);
    const Scalar deltaX = S2 * p1 * xp * yp + p2 * (rp2 + S2 * xp * xp);
    const Scalar deltaY = S2 * p2 * xp * yp + p1 * (rp2 + S2 * yp * yp);
    const Scalar xpp = xp * cdist + deltaX;
    const Scalar ypp = yp * cdist + deltaY;
    dist.x() = xpp;
    dist.y() = ypp;

    if constexpr (!std::is_same_v<DerivedJundist, std::nullptr_t>) {
      BASALT_ASSERT(d_dist_d_undist);

      const Scalar dcdist_d_r2 = k1 + S2 * k2 * rp2;
      const Scalar dcdist_d_xp = dcdist_d_r2 * S2 * xp;
      const Scalar dcdist_d_yp = dcdist_d_r2 * S2 * yp;

      const Scalar ddeltaX_d_xp = S2 * p1 * yp + S2 * S3 * p2 * xp;
      const Scalar ddeltaX_d_yp = S2 * p1 * xp + S2 * p2 * yp;
      const Scalar ddeltaY_d_xp = S2 * p2 * yp + S2 * p1 * xp;
      const Scalar ddeltaY_d_yp = S2 * p2 * xp + S2 * S3 * p1 * yp;

      const Scalar dxpp_dxp = cdist + xp * dcdist_d_xp + ddeltaX_d_xp;
      const Scalar dxpp_dyp = xp * dcdist_d_yp + ddeltaX_d_yp;
      const Scalar dypp_dxp = yp * dcdist_d_xp + ddeltaY_d_xp;
      const Scalar dypp_dyp = cdist + yp * dcdist_d_yp + ddeltaY_d_yp;

      (*d_dist_d_undist)(0, 0) = dxpp_dxp;
      (*d_dist_d_undist)(0, 1) = dxpp_dyp;
      (*d_dist_d_undist)(1, 0) = dypp_dxp;
      (*d_dist_d_undist)(1, 1) = dypp_dyp;
    } else {
      UNUSED(d_dist_d_undist);
    }
  }

  template <class DerivedPoint2D, class DerivedPoint3D,
            class DerivedJ2D = std::nullptr_t,
            class DerivedJparam = std::nullptr_t>
  inline bool unproject(const Eigen::MatrixBase<DerivedPoint2D>& proj,
                        Eigen::MatrixBase<DerivedPoint3D>& p3d,
                        DerivedJ2D d_p3d_d_proj = nullptr,
                        DerivedJparam d_p3d_d_param = nullptr) const {
    checkUnprojectionDerivedTypes<DerivedPoint2D, DerivedPoint3D, DerivedJ2D,
                                  DerivedJparam, N>();
    const typename EvalOrReference<DerivedPoint2D>::Type proj_eval(proj);

    const Scalar& fx = param_[0];
    const Scalar& fy = param_[1];
    const Scalar& cx = param_[2];
    const Scalar& cy = param_[3];

    const Scalar& u = proj_eval[0];
    const Scalar& v = proj_eval[1];

    const Scalar x0 = (u - cx) / fx;
    const Scalar y0 = (v - cy) / fy;

    Vec2 dist{x0, y0};
    Vec2 undist{dist};
    const Scalar EPS = Sophus::Constants<Scalar>::epsilonSqrt();
    constexpr int N = 5;
    for (int i = 0; i < N; i++) {
      Mat22 J{};
      Vec2 fundist{};
      distort(undist, fundist, &J);
      Vec2 residual = fundist - dist;
      undist -= J.inverse() * residual;
      if (residual.norm() < EPS) {
        break;
      }
    }
    const Scalar xp = undist.x();
    const Scalar yp = undist.y();

    const Scalar norm_inv = S1 / sqrt(xp * xp + yp * yp + S1);
    p3d.setZero();
    p3d[0] = xp * norm_inv;
    p3d[1] = yp * norm_inv;
    p3d[2] = norm_inv;

    if constexpr (!std::is_same_v<DerivedJ2D, std::nullptr_t> ||
                  !std::is_same_v<DerivedJparam, std::nullptr_t>) {
      BASALT_ASSERT(false);
    }
    UNUSED(d_p3d_d_proj);
    UNUSED(d_p3d_d_param);

    const Scalar rp2 = xp * xp + yp * yp;
    bool in_injective_area = rpmax_ == S0 ? true : rp2 <= rpmax_ * rpmax_;
    bool is_valid = in_injective_area;

    return is_valid;
  }

  inline void setFromInit(const Vec4& init) {
    param_.setZero();
    param_[0] = init[0];
    param_[1] = init[1];
    param_[2] = init[2];
    param_[3] = init[3];
    rpmax_ = S0;
  }

  void operator+=(const VecN& inc) {
    param_ += inc;
    rpmax_ = computeRpmax();
  }

  const VecN& getParam() const { return param_; }

  Scalar getRpmax() const { return rpmax_; }

  static Eigen::aligned_vector<PinholeRadtan4Camera> getTestProjections() {
    Eigen::aligned_vector<PinholeRadtan4Camera> res;
    VecN vec1{};
    vec1 << 269.0600776672363, 269.1679859161377, 324.3333053588867,
        245.22674560546875, 0.1, -0.05, -0.00018, 0.00004;
    res.emplace_back(vec1);
    return res;
  }

  static Eigen::aligned_vector<Eigen::Vector2i> getTestResolutions() {
    Eigen::aligned_vector<Eigen::Vector2i> res;
    res.emplace_back(640, 480);
    return res;
  }

  EIGEN_MAKE_ALIGNED_OPERATOR_NEW
 private:
  VecN param_;
  Scalar rpmax_;
};

}  // namespace basalt

#undef SN1
#undef S0
#undef S1
#undef S2
#undef S3
